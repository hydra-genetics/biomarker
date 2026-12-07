__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2021, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule tmb:
    input:
        vcf="annotation/background_annotation/{sample}_{type}.background_annotation.vcf.gz",
    output:
        tmb=temp("biomarker/tmb/{sample}_{type}.TMB.txt"),
    params:
        af_germline_lower_limit=config.get("tmb", {}).get("af_germline_lower_limit", 0.47),
        af_germline_upper_limit=config.get("tmb", {}).get("af_germline_upper_limit", 0.53),
        af_lower_limit=config.get("tmb", {}).get("af_lower_limit", 0.05),
        af_upper_limit=config.get("tmb", {}).get("af_upper_limit", 0.95),
        artifacts=config.get("tmb", {}).get("artifacts", ""),
        background_panel=config.get("tmb", {}).get("background", ""),
        background_sd_limit=config.get("tmb", {}).get("background_sd_limit", 5),
        db1000g_limit=config.get("tmb", {}).get("db1000g_limit", 0.0001),
        dp_limit=config.get("tmb", {}).get("dp_limit", 200),
        filter_genes=config.get("tmb", {}).get("filter_genes", ""),
        filter_nr_observations=config.get("tmb", {}).get("filter_nr_observations", 1),
        filter_regions=config.get("tmb", {}).get("filter_regions", []),
        gnomad_limit=config.get("tmb", {}).get("gnomad_limit", 0.0001),
        nr_avg_germline_snvs=config.get("tmb", {}).get("nr_avg_germline_snvs", 2.0),
        nssnv_tmb_correction=config.get("tmb", {}).get("nssnv_tmb_correction", 0.84),
        variant_type_list=config.get("tmb", {}).get("variant_type_list", ["missense_variant", "stop_gained", "stop_lost"]),
        vd_limit=config.get("tmb", {}).get("vd_limit", 20),
    log:
        "biomarker/tmb/{sample}_{type}.TMB.txt.log",
    benchmark:
        repeat("biomarker/tmb/{sample}_{type}.TMB.txt.benchmark.tsv", config.get("tmb", {}).get("benchmark_repeats", 1))
    threads: config.get("tmb", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("tmb", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("tmb", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("tmb", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("tmb", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("tmb", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("tmb", {}).get("container", config["default_container"])
    message:
        "{rule}: calculate TMB in tmb/{rule}/{wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/tmb.py"


rule tmb_cnv_aware:
    input:
        vcf="annotation/background_annotation/{sample}_{type}.background_annotation.vcf.gz",
        cns="cnv_sv/cnvkit_call/{sample}_{type}.pathology_purecn.loh.cns",
    output:
        tmb=temp("biomarker/tmb_cnv_aware/{sample}_{type}.TMB.txt"),
    params:
        af_germline_lower_limit=config.get("tmb_cnv_aware", {}).get("af_germline_lower_limit", 0.47),
        af_germline_upper_limit=config.get("tmb_cnv_aware", {}).get("af_germline_upper_limit", 0.53),
        af_lower_limit=config.get("tmb_cnv_aware", {}).get("af_lower_limit", 0.05),
        af_upper_limit=config.get("tmb_cnv_aware", {}).get("af_upper_limit", 0.95),
        artifacts=config.get("tmb_cnv_aware", {}).get("artifacts", ""),
        background_panel=config.get("tmb_cnv_aware", {}).get("background", ""),
        background_sd_limit=config.get("tmb_cnv_aware", {}).get("background_sd_limit", 5),
        cn_baf_tolerance=config.get("tmb_cnv_aware", {}).get("cn_baf_tolerance", 0.05),
        db1000g_limit=config.get("tmb_cnv_aware", {}).get("db1000g_limit", 0.0001),
        dp_limit=config.get("tmb_cnv_aware", {}).get("dp_limit", 200),
        filter_genes=config.get("tmb_cnv_aware", {}).get("filter_genes", ""),
        filter_nr_observations=config.get("tmb_cnv_aware", {}).get("filter_nr_observations", 1),
        filter_regions=config.get("tmb_cnv_aware", {}).get("filter_regions", []),
        germline_comparison_corrections=config.get("tmb_cnv_aware", {}).get("germline_comparison_corrections", {}),
        gnomad_limit=config.get("tmb_cnv_aware", {}).get("gnomad_limit", 0.0001),
        nm_limit=config.get("tmb_cnv_aware", {}).get("nm_limit", 4),
        indel_variant_type_list=config.get("tmb_cnv_aware", {}).get(
            "indel_variant_type_list",
            [
                "frameshift_variant",
                "inframe_insertion",
                "inframe_deletion",
                "stop_gained",
                "stop_lost",
                "start_lost",
                "protein_altering_variant",
            ],
        ),
        nr_avg_germline_incl_indels=config.get("tmb_cnv_aware", {}).get("nr_avg_germline_incl_indels", 0.0),
        nr_avg_germline_incl_synonymous=config.get("tmb_cnv_aware", {}).get("nr_avg_germline_incl_synonymous", 0.0),
        nr_avg_germline_incl_synonymous_and_indels=config.get("tmb_cnv_aware", {}).get(
            "nr_avg_germline_incl_synonymous_and_indels", 0.0
        ),
        nr_avg_germline_snvs=config.get("tmb_cnv_aware", {}).get("nr_avg_germline_snvs", 2.0),
        nssnv_tmb_correction=config.get("tmb_cnv_aware", {}).get("nssnv_tmb_correction", 0.84),
        pmean_limit=config.get("tmb_cnv_aware", {}).get("pmean_limit", 15),
        synonymous_variant_type_list=config.get("tmb_cnv_aware", {}).get(
            "synonymous_variant_type_list", ["synonymous_variant", "stop_retained_variant"]
        ),
        tmb_correction_incl_indels=config.get("tmb_cnv_aware", {}).get(
            "tmb_correction_incl_indels", config.get("tmb_cnv_aware", {}).get("nssnv_tmb_correction", 0.84)
        ),
        tmb_correction_incl_synonymous=config.get("tmb_cnv_aware", {}).get(
            "tmb_correction_incl_synonymous", config.get("tmb_cnv_aware", {}).get("nssnv_tmb_correction", 0.84)
        ),
        tmb_correction_incl_synonymous_and_indels=config.get("tmb_cnv_aware", {}).get(
            "tmb_correction_incl_synonymous_and_indels",
            config.get("tmb_cnv_aware", {}).get("nssnv_tmb_correction", 0.84),
        ),
        variant_type_list=config.get("tmb_cnv_aware", {}).get(
            "variant_type_list", ["missense_variant", "stop_gained", "stop_lost"]
        ),
        vd_limit=config.get("tmb_cnv_aware", {}).get("vd_limit", 20),
    log:
        "biomarker/tmb_cnv_aware/{sample}_{type}.TMB.txt.log",
    benchmark:
        repeat(
            "biomarker/tmb_cnv_aware/{sample}_{type}.TMB.txt.benchmark.tsv",
            config.get("tmb_cnv_aware", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("tmb_cnv_aware", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("tmb_cnv_aware", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("tmb_cnv_aware", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("tmb_cnv_aware", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("tmb_cnv_aware", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("tmb_cnv_aware", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("tmb_cnv_aware", {}).get("container", config["default_container"])
    message:
        "{rule}: calculate copy-number-aware TMB in tmb_cnv_aware/{rule}/{wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/tmb_cnv_aware.py"
