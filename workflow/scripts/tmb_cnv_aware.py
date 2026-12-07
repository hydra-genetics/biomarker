
import gzip


def read_bedfile(filter_regions_dict, in_bed):
    for line in in_bed:
        columns = line.strip().split("\t")
        chrom = columns[0]
        if chrom not in filter_regions_dict:
            filter_regions_dict[chrom] = []
        filter_regions_dict[chrom].append([int(columns[1]), int(columns[2])])
    return filter_regions_dict


def read_cns_segments(cns_path):
    """
    Read a CNVkit purity/BAF-aware `.loh.cns` file (produced by `cnvkit call
    --purity <tc> --vcf <germline.vcf>`) into a per-chromosome sorted list of
    [start, end, baf]. `baf` is CNVkit's per-segment fitted B-allele-frequency
    (not folded, so it can be below 0.5; on the same raw AF scale as any
    individual variant's AF - not purity/ploidy-rescaled the way cn/cn1/cn2 are),
    or None when the segment had too few germline SNPs for CNVkit to fit one
    (routinely empty in a targeted panel, not a rare edge case).

    param cns_path: path to a CNVkit .loh.cns file
    return: dict {chrom: [[start, end, baf_or_None], ...]}, sorted by start
    """
    cns_dict = {}
    with open(cns_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        chrom_i = header.index("chromosome")
        start_i = header.index("start")
        end_i = header.index("end")
        baf_i = header.index("baf")
        for line in f:
            if not line.strip():
                continue
            columns = line.rstrip("\n").split("\t")
            chrom = columns[chrom_i]
            start = int(columns[start_i])
            end = int(columns[end_i])
            baf = float(columns[baf_i]) if columns[baf_i] != "" else None
            cns_dict.setdefault(chrom, []).append([start, end, baf])
    for chrom in cns_dict:
        cns_dict[chrom].sort(key=lambda seg: seg[0])
    return cns_dict


def lookup_local_baf(cns_dict, chrom, pos):
    """
    Find the fitted baf of the CNVkit segment covering a genomic position.

    param cns_dict: dict created by read_cns_segments
    param chrom: chromosome name (must match the .loh.cns file's naming)
    param pos: 1-based genomic position
    return: baf (float), or None if uncovered or the segment's baf was empty
    """
    for start, end, baf in cns_dict.get(chrom, []):
        if start <= pos <= end:
            return baf
    return None


def is_likely_germline(af, baf, af_germline_lower_limit, af_germline_upper_limit, baf_tolerance):
    """
    Decide whether an observed AF looks like a germline call. Without local
    CN/BAF information this is the original fixed-window heuristic (assumes a
    plain diploid heterozygous SNP at ~50% AF). When CNVkit fitted a reliable
    baf for the covering segment, a germline SNP there clusters near baf or
    its mirror (1 - baf) instead of near 0.5, so both are checked.

    param af: observed variant allele fraction
    param baf: local segment's fitted CNVkit baf, or None if unavailable
    param af_germline_lower_limit: lower bound of the diploid germline window
    param af_germline_upper_limit: upper bound of the diploid germline window
    param baf_tolerance: +/- tolerance around baf / (1 - baf)
    return: True if af looks like a germline call
    """
    if baf is None:
        return af_germline_lower_limit <= af <= af_germline_upper_limit
    return abs(af - baf) <= baf_tolerance or abs(af - (1 - baf)) <= baf_tolerance


# Germline modes for the AF-based germline check. cn_aware is the main TMB; the others are reported for
# comparison: fixed_window uses only the fixed diploid window, no_germline_af_filter has no germline AF window
# (af_lower_limit and af_upper_limit still apply in every mode).
GERMLINE_MODES = ("cn_aware", "fixed_window", "no_germline_af_filter")
GERMLINE_MODE_LABELS = {
    "cn_aware": "",
    "fixed_window": " (germline fixed window)",
    "no_germline_af_filter": " (no germline AF filter)",
}
COUNT_NAMES = ("snvs", "incl_synonymous", "incl_indels", "incl_synonymous_and_indels")
COUNT_LABELS = {
    "snvs": "",
    "incl_synonymous": " incl. synonymous SNVs",
    "incl_indels": " incl. INDELs",
    "incl_synonymous_and_indels": " incl. synonymous SNVs and INDELs",
}


def correction_name(count_name, mode):
    """
    Name of the (nr_avg_germline, correction) pair for a count and germline mode, e.g. "incl_indels" for the
    CN-aware mode and "incl_indels_fixed_window" or "snvs_no_germline_af_filter" for the others.
    """
    return count_name if mode == "cn_aware" else f"{count_name}_{mode}"


def germline_comparison_corrections(corrections):
    """
    Check the corrections for the counts with the comparison germline modes and return them as
    {name: (nr_avg_germline, correction)}. Only mode-suffixed names are accepted, so that these settings cannot
    override the corrections of the CN-aware counts.
    """
    valid_names = {correction_name(count_name, mode) for mode in GERMLINE_MODES[1:] for count_name in COUNT_NAMES}
    corrections = corrections or {}
    invalid_names = sorted(set(corrections) - valid_names)
    if invalid_names:
        raise ValueError(
            f"Unknown germline_comparison_corrections keys: {', '.join(invalid_names)}. "
            f"Valid keys: {', '.join(sorted(valid_names))}"
        )
    return {name: tuple(values) for name, values in corrections.items()}


def resolve_correction(default, override):
    """
    Combine a default (nr_avg_germline, correction) pair with an optional override pair, where None in the
    override keeps the default value.
    """
    if override is None:
        return default
    nr_avg_germline, correction = override
    return (
        default[0] if nr_avg_germline is None else nr_avg_germline,
        default[1] if correction is None else correction,
    )


def tmb(
    vcf, artifacts_filename, background_panel_filename, output_tmb, filter_genes_filename, filter_nr_observations,
    filter_regions, dp_limit, ad_limit, af_lower_limit, af_upper_limit, af_germline_lower_limit,
    af_germline_upper_limit, gnomad_limit, db1000g_limit, background_sd_limit, nr_avg_germline_snvs,
    nssnv_tmb_correction, variant_type_list, cns_filename, cn_baf_tolerance, pmean_limit, nm_limit,
    synonymous_variant_type_list=None, indel_variant_type_list=None, additional_tmb_corrections=None,
):
    if synonymous_variant_type_list is None:
        synonymous_variant_type_list = ["synonymous_variant", "stop_retained_variant"]
    if indel_variant_type_list is None:
        indel_variant_type_list = [
            "frameshift_variant", "inframe_insertion", "inframe_deletion", "stop_gained", "stop_lost", "start_lost",
            "protein_altering_variant",
        ]
    # (nr_avg_germline, correction) per additional count. Defaults: no germline correction, same correction factor
    # as the nonsynonymous SNV TMB, until they are calibrated for each variant definition.
    corrections = {
        name: (0.0, nssnv_tmb_correction)
        for name in ("incl_synonymous", "incl_indels", "incl_synonymous_and_indels")
    }
    additional_tmb_corrections = additional_tmb_corrections or {}
    valid_names = set(corrections) | {
        correction_name(count_name, mode) for mode in GERMLINE_MODES[1:] for count_name in COUNT_NAMES
    }
    invalid_names = sorted(set(additional_tmb_corrections) - valid_names)
    if invalid_names:
        raise ValueError(f"Unknown TMB correction names: {', '.join(invalid_names)}")
    for name in list(corrections):
        corrections[name] = resolve_correction(corrections[name], additional_tmb_corrections.get(name))
    # The counts with another germline mode default to the corrections of the same count with the CN-aware mode
    corrections["snvs"] = (nr_avg_germline_snvs, nssnv_tmb_correction)
    for mode in GERMLINE_MODES[1:]:
        for count_name in COUNT_NAMES:
            name = correction_name(count_name, mode)
            corrections[name] = resolve_correction(corrections[count_name], additional_tmb_corrections.get(name))

    '''Problematic regions'''
    filter_regions_dict = {}
    for filter_bed_file in filter_regions:
        filter_regions_dict = read_bedfile(filter_regions_dict, open(filter_bed_file))

    FFPE_SNV_artifacts = {}
    FFPE_INDEL_artifacts = {}
    if artifacts_filename == "":
        filter_nr_observations = 1
    else:
        artifacts = open(artifacts_filename)
        header = True
        for line in artifacts:
            columns = line.strip().split("\t")
            if header:
                header = False
                continue
            chrom = columns[0]
            pos = columns[1]
            key = chrom + "_" + pos
            type = columns[2]
            max_observations = 0
            i = 0
            for observation in columns[3:]:
                if i % 3 == 0:
                    if int(observation) > max_observations:
                        max_observations = int(observation)
                i += 1
            if type == "SNV":
                FFPE_SNV_artifacts[key] = max_observations
            else:
                FFPE_INDEL_artifacts[key] = max_observations

    '''Background'''
    gvcf_panel_dict = {}
    if background_panel_filename != "":
        background_panel = open(background_panel_filename)
        next(background_panel)
        for line in background_panel:
            columns = line.strip().split()
            chrom = columns[0]
            pos = columns[1]
            key = chrom + "_" + pos
            median = float(columns[2])
            sd = float(columns[3])
            gvcf_panel_dict[key] = [median, sd]

    '''Filter genes'''
    filter_gene_dict = {}
    if filter_genes_filename != "":
        filter_genes = open(filter_genes_filename)
        for line in filter_genes:
            filter_gene_dict[line.strip()] = ""

    '''Local copy-number/BAF, for CN-aware germline detection'''
    cns_dict = read_cns_segments(cns_filename)

    nr_SNV_TMB = {mode: 0 for mode in GERMLINE_MODES}
    nr_synonymous_SNV = {mode: 0 for mode in GERMLINE_MODES}
    nr_INDEL = {mode: 0 for mode in GERMLINE_MODES}
    germline_excluded = []
    germline_excluded_fixed_window_only = []
    header = True
    prev_pos = ""
    prev_chrom = ""
    TMB_SNV = []
    synonymous_SNV = []
    TMB_INDEL = []
    vep_dict = {}
    with gzip.open(vcf, 'rt') as vcf_infile:
        file_content = vcf_infile.read().split("\n")
        for line in file_content:
            if line == "":
                continue
            if header:
                if line[:6] == "#CHROM":
                    header = False
                if line[:14] == "##INFO=<ID=CSQ":
                    vep_string = line.split("Format: ")[1]
                    vep_list = vep_string.split("|")
                    i = 0
                    for v in vep_list:
                        vep_dict[v] = i
                        i += 1
                continue
            lline = line.strip().split("\t")
            chrom = lline[0]
            pos = lline[1]
            if chrom == prev_chrom and pos == prev_pos:
                continue
            prev_pos = pos
            prev_chrom = chrom
            key = chrom + "_" + pos
            ref = lline[3]
            alt = lline[4]
            filter = lline[6]
            INFO = lline[7]
            INFO_list = INFO.split(";")
            AF_index = -1
            Caller_index = 0
            PMEAN_index = -1
            NM_index = -1
            i = 0
            for info in INFO_list:
                if info[:3] == "AF=":
                    AF_index = i
                if info[:8] == "CALLERS=":
                    Caller_index = i
                if info[:6] == "PMEAN=":
                    PMEAN_index = i
                if info[:3] == "NM=":
                    NM_index = i
                i += 1
            if AF_index == -1:
                continue
            AF = float(INFO_list[AF_index][3:])
            PMEAN = float(INFO_list[PMEAN_index][6:]) if PMEAN_index != -1 else None
            NM = float(INFO_list[NM_index][3:]) if NM_index != -1 else None
            Callers = INFO_list[Caller_index]
            nr_Callers = len(Callers.split(","))
            if nr_Callers < 2:
                continue
            VEP_INFO = INFO.split("CSQ=")[1].split("|")
            Variant_type = VEP_INFO[vep_dict["Consequence"]].split("&")
            db1000G = VEP_INFO[vep_dict["AF"]]
            if db1000G == "":
                db1000G = 0
            else:
                db1000G = float(db1000G)
            GnomAD = VEP_INFO[vep_dict["MAX_AF"]]
            if GnomAD == "":
                GnomAD = 0
            else:
                GnomAD = float(GnomAD)
            FORMAT = lline[8].split(":")
            AD_index = 0
            DP_index = 0
            VD_index = 0
            i = 0
            for f in FORMAT:
                if f == "AD":
                    AD_index = i
                elif f == "DP":
                    DP_index = i
                elif f == "VD":
                    VD_index = i
                i += 1
            DATA = lline[9].split(":")
            AD = DATA[AD_index].split(",")
            if len(AD) == 2:
                VD = int(AD[1])
            else:
                VD = int(DATA[VD_index])
            DP = int(DATA[DP_index])

            # SNVs are counted for TMB; INDELs only for the additional count
            Observations = 0
            is_snv = len(ref) == 1 and len(alt) == 1
            is_indel = len(ref) != len(alt)
            if not (is_snv or is_indel):
                continue

            # Artifact observations
            artifact_dict = FFPE_SNV_artifacts if is_snv else FFPE_INDEL_artifacts
            if key in artifact_dict:
                Observations = artifact_dict[key]

            # Gene name
            gene_name = VEP_INFO[vep_dict["SYMBOL"]]

            # Germline check on AF per germline mode: local copy-number/BAF-aware, fixed diploid window, or none
            local_baf = lookup_local_baf(cns_dict, chrom, int(pos))
            looks_germline = {
                "cn_aware": is_likely_germline(
                    AF, local_baf, af_germline_lower_limit, af_germline_upper_limit, cn_baf_tolerance
                ),
                "fixed_window": is_likely_germline(
                    AF, None, af_germline_lower_limit, af_germline_upper_limit, cn_baf_tolerance
                ),
                "no_germline_af_filter": False,
            }

            # Read-quality signature: mean read position and mean mismatches per read
            ok_pmean = PMEAN is None or PMEAN >= pmean_limit
            ok_nm = NM is None or NM <= nm_limit

            # TMB
            if (DP > dp_limit and VD > ad_limit and AF >= af_lower_limit and AF <= af_upper_limit and
                    ok_pmean and ok_nm and
                    GnomAD <= gnomad_limit and db1000G <= db1000g_limit and
                    Observations < filter_nr_observations and INFO.find("Complex") == -1) and gene_name not in filter_gene_dict:
                panel_median = 1000
                panel_sd = 1000
                pos_sd = 1000
                key2 = key[3:]
                if key2 in gvcf_panel_dict:
                    panel_median = gvcf_panel_dict[key2][0]
                    panel_sd = gvcf_panel_dict[key2][1]
                if panel_sd > 0.0:
                    pos_sd = (AF - panel_median) / panel_sd
                if background_panel_filename == "" or pos_sd > background_sd_limit:
                    ok_variant_type = is_snv and any(vt in variant_type_list for vt in Variant_type)
                    synonymous = is_snv and not ok_variant_type and any(
                        vt in synonymous_variant_type_list for vt in Variant_type
                    )
                    ok_indel = is_indel and any(vt in indel_variant_type_list for vt in Variant_type)
                    if ok_variant_type or synonymous or ok_indel:
                        filter_region = False
                        if chrom in filter_regions_dict:
                            for region in filter_regions_dict[chrom]:
                                if int(pos) >= region[0] and int(pos) <= region[1]:
                                    filter_region = True
                                    break
                        if not filter_region:
                            variant = [line, panel_median, panel_sd, AF, pos_sd]
                            if ok_variant_type:
                                category, counter = "SNV", nr_SNV_TMB
                            elif synonymous:
                                category, counter = "synonymous SNV", nr_synonymous_SNV
                            else:
                                category, counter = "INDEL", nr_INDEL
                            for mode in GERMLINE_MODES:
                                if not looks_germline[mode]:
                                    counter[mode] += 1
                            if looks_germline["fixed_window"] and not looks_germline["cn_aware"]:
                                germline_excluded_fixed_window_only.append(variant + [category, local_baf])
                            if looks_germline["cn_aware"]:
                                germline_excluded.append(variant + [category, local_baf])
                            elif ok_variant_type:
                                TMB_SNV.append(variant)
                            elif synonymous:
                                synonymous_SNV.append(variant)
                            else:
                                TMB_INDEL.append(variant)

    def corrected_tmb(nr_variants, nr_avg_germline, correction):
        return max((nr_variants - nr_avg_germline) * correction, 0)

    for mode in GERMLINE_MODES:
        suffix = GERMLINE_MODE_LABELS[mode]
        nr_variants_per_count = {
            "snvs": nr_SNV_TMB[mode],
            "incl_synonymous": nr_SNV_TMB[mode] + nr_synonymous_SNV[mode],
            "incl_indels": nr_SNV_TMB[mode] + nr_INDEL[mode],
            "incl_synonymous_and_indels": nr_SNV_TMB[mode] + nr_synonymous_SNV[mode] + nr_INDEL[mode],
        }
        for count_name in COUNT_NAMES:
            label = COUNT_LABELS[count_name] + suffix
            nr_variants = nr_variants_per_count[count_name]
            correction = corrections[correction_name(count_name, mode)]
            output_tmb.write(f"TMB{label}:\t" + str(corrected_tmb(nr_variants, *correction)) + "\n")
            output_tmb.write(f"Number of variants{label}:\t" + str(nr_variants) + "\n")

    def write_variants(variants, extra_columns=None):
        for variant in variants:
            if background_panel_filename == "":
                out_line = variant[0]
            else:
                out_line = (
                    variant[0] + "\t" + "{:.4f}".format(variant[1]) + "\t" + "{:.4f}".format(variant[2]) + "\t" +
                    "\t" + "{:.4f}".format(variant[3]) + "\t" + "{:.2f}".format(variant[4])
                )
            if extra_columns is not None:
                out_line += "\t" + "\t".join(extra_columns(variant))
            output_tmb.write(out_line + "\n")

    write_variants(TMB_SNV)
    output_tmb.write("Synonymous SNVs:\t" + str(nr_synonymous_SNV["cn_aware"]) + "\n")
    write_variants(synonymous_SNV)
    output_tmb.write("INDELs:\t" + str(nr_INDEL["cn_aware"]) + "\n")
    write_variants(TMB_INDEL)

    # Variants that pass every other filter but are left out by the CN-aware germline check, and those left out
    # only by the fixed window, with the variant category and the BAF of the covering segment (empty if none)
    def category_and_baf(variant):
        return [variant[5], "" if variant[6] is None else "{:.4f}".format(variant[6])]

    output_tmb.write("Germline excluded (CN-aware):\t" + str(len(germline_excluded)) + "\n")
    write_variants(germline_excluded, category_and_baf)
    output_tmb.write(
        "Germline excluded (fixed window only):\t" + str(len(germline_excluded_fixed_window_only)) + "\n"
    )
    write_variants(germline_excluded_fixed_window_only, category_and_baf)


if __name__ == "__main__":
    tmb(
        snakemake.input.vcf,
        snakemake.params.artifacts,
        snakemake.params.background_panel,
        open(snakemake.output.tmb, "w"),
        snakemake.params.filter_genes,
        snakemake.params.filter_nr_observations,
        snakemake.params.filter_regions,
        snakemake.params.dp_limit,
        snakemake.params.vd_limit,
        snakemake.params.af_lower_limit,
        snakemake.params.af_upper_limit,
        snakemake.params.af_germline_lower_limit,
        snakemake.params.af_germline_upper_limit,
        snakemake.params.gnomad_limit,
        snakemake.params.db1000g_limit,
        snakemake.params.background_sd_limit,
        snakemake.params.nr_avg_germline_snvs,
        snakemake.params.nssnv_tmb_correction,
        snakemake.params.variant_type_list,
        snakemake.input.cns,
        snakemake.params.cn_baf_tolerance,
        snakemake.params.pmean_limit,
        snakemake.params.nm_limit,
        # Optional, so pipelines that override this rule's params without them keep working
        synonymous_variant_type_list=snakemake.params.get("synonymous_variant_type_list"),
        indel_variant_type_list=snakemake.params.get("indel_variant_type_list"),
        additional_tmb_corrections={
            **{
                name: (snakemake.params.get(f"nr_avg_germline_{name}"), snakemake.params.get(f"tmb_correction_{name}"))
                for name in ("incl_synonymous", "incl_indels", "incl_synonymous_and_indels")
            },
            **germline_comparison_corrections(snakemake.params.get("germline_comparison_corrections")),
        },
    )
