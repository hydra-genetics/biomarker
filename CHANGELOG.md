# Changelog

## [0.12.0](https://github.com/hydra-genetics/biomarker/compare/v0.11.0...v0.12.0) (2026-12-07)


### Features

* report tmb_cnv_aware counts with fixed-window and no AF-based germline filtering for comparison ([73e8711](https://github.com/hydra-genetics/biomarker/commit/73e87116aaa73252f7e3dac2503f0b46e4a880fd))
* report tmb_cnv_aware counts with fixed-window and no AF-based germline filtering for comparison ([84a6589](https://github.com/hydra-genetics/biomarker/commit/84a6589a89927df73dd439432f35c152b1c7a85f))


### Bug Fixes

* address tmb_cnv_aware review comments ([89497f6](https://github.com/hydra-genetics/biomarker/commit/89497f688d02ca5b82550ff0b184a4285d7dd050))

## [0.11.0](https://github.com/hydra-genetics/biomarker/compare/v0.10.0...v0.11.0) (2026-10-19)


### Features

* add TMB counts including synonymous SNVs and protein-altering … ([c9c7e2c](https://github.com/hydra-genetics/biomarker/commit/c9c7e2c4650251f2cb19004031773846292078e3))
* add TMB counts including synonymous SNVs and protein-altering INDELs to tmb_cnv_aware ([a3b12fb](https://github.com/hydra-genetics/biomarker/commit/a3b12fb8c53732ae5a64ac4ad7feedb7a085d78b))

## [0.10.0](https://github.com/hydra-genetics/biomarker/compare/v0.9.0...v0.10.0) (2026-09-17)


### Features

* added a new TMB estimation (based on the old) with CNV-aware ge… ([63b3a21](https://github.com/hydra-genetics/biomarker/commit/63b3a216fcd2168fd861886ff97901d5409f01c8))
* added a new TMB estimation (based on the old) with CNV-aware germline filtering ([4b964bc](https://github.com/hydra-genetics/biomarker/commit/4b964bcb90c8460b298fff1fb743dc0aa966f710))

## [0.9.0](https://github.com/hydra-genetics/biomarker/compare/v0.8.0...v0.9.0) (2026-05-13)


### Features

* added the entire fragmentomics_metrics pipeline ([2aa57b6](https://github.com/hydra-genetics/biomarker/commit/2aa57b6dc076386bff1b26fa1608cf4048f9acc0))
* added the entire fragmentomics_metrics pipeline ([cf61eb0](https://github.com/hydra-genetics/biomarker/commit/cf61eb02a5f2c18f94a8153bc06bc2a85ba73854))


### Bug Fixes

* a lot of pathways that needed updates ([d6643f0](https://github.com/hydra-genetics/biomarker/commit/d6643f0ecb2fc4ed9e5ba69a9b1ed5232bb45fc3))
* awk ([77da672](https://github.com/hydra-genetics/biomarker/commit/77da6722c68afa5242fe0dbb89aa358a0633f3fb))
* awk script ([25c005e](https://github.com/hydra-genetics/biomarker/commit/25c005e2286a5f53e1e9ffc57bea420602ab7ae9))
* awk script ([04fa2d0](https://github.com/hydra-genetics/biomarker/commit/04fa2d04851bbec6c8590487bdb6aa37f16119b4))
* awk script ([e677748](https://github.com/hydra-genetics/biomarker/commit/e6777483de63b01b6d1da7106058b5de59dbbf68))
* corrected depth caluclations to specific panel design ([09ad284](https://github.com/hydra-genetics/biomarker/commit/09ad284dac48fc17667c2844a5817a5b71fbd79f))
* easier configuration ([87db1a1](https://github.com/hydra-genetics/biomarker/commit/87db1a14b38edcb3d70804e8d3ee39c282b2a36e))
* make R scripts take snakemake inputs and outputs ([8f44e46](https://github.com/hydra-genetics/biomarker/commit/8f44e4626fd848cc5e18ced6b50e507df3efd3ee))
* overlapping regions counted once ([c2203db](https://github.com/hydra-genetics/biomarker/commit/c2203dbdaa53c72d83b009b135bff2b862c24ed6))
* paths and awk ([7430288](https://github.com/hydra-genetics/biomarker/commit/74302881dab2353559d834883cc4966dd8d0974a))
* pipefail ([47a62fe](https://github.com/hydra-genetics/biomarker/commit/47a62feefc2c067be31f26b1933c9d2adb67acb9))
* R handling of quote characters ([027f7be](https://github.com/hydra-genetics/biomarker/commit/027f7be4648ce27ef6c7d697d1f057b3cc3f0605))
* R handling of quote characters ([1c8155c](https://github.com/hydra-genetics/biomarker/commit/1c8155c976b9b8f8ceb03d10fcb0d41fb95a1637))
* R script separator ([94591ca](https://github.com/hydra-genetics/biomarker/commit/94591ca9db1022cbded0edd263c33f4a599cefb0))
* refactor all awk field refs to -v positional variables for cluster stability ([1fb6371](https://github.com/hydra-genetics/biomarker/commit/1fb63718f8109a613290b7c20472b4e1651164e6))
* remove dollar signs from awk and clean up backslashes for shell pipeline ([ef08b63](https://github.com/hydra-genetics/biomarker/commit/ef08b634fb9d83ad8620b350a0d7352777afde6e))
* resolve absolute path lint by removing /dev/stderr ([10c4dda](https://github.com/hydra-genetics/biomarker/commit/10c4ddadb3e3af9603666ebf6228abe4de49621a))
* resolve if_else size mismatch in depth normalization scripts ([cd64cd0](https://github.com/hydra-genetics/biomarker/commit/cd64cd0198069dc0a13abe71b937be833becdb0a))
* resolve R script sum() errors by fixing awk delimiters and column orders ([6a69125](https://github.com/hydra-genetics/biomarker/commit/6a69125754e77138fd96c917d12b681780f15efc))
* resolve R technical crash and implement strict data validation across fragmentomics pipeline ([67a56f4](https://github.com/hydra-genetics/biomarker/commit/67a56f4537e9a8550c6e2962d30d5fb023acf8e5))
* restore Snakemake escaping for awk script ([6237fe6](https://github.com/hydra-genetics/biomarker/commit/6237fe63aeea352e5d4184b527992e9d309fcd80))
* standardize filtered BED to 6-col (chr,start,stop,gene,exon,strand) and update all downstream column indices ([ab04d8a](https://github.com/hydra-genetics/biomarker/commit/ab04d8abb0596e149a5721f9d710e2c27f1792c4))
* use robust awk|cut pipeline to avoid indirect field reference bug ([b3e2152](https://github.com/hydra-genetics/biomarker/commit/b3e21523a699c65f0ee080a41a01df62d78a4c8a))
* use single-dollar field refs in single-quoted awk to prevent indirect reference bug ([a2e5105](https://github.com/hydra-genetics/biomarker/commit/a2e5105c6e2b1f36099478c198e4dcee4a210344))


### Reverts

* restore 8-column BED format (chr,start,stop,ens_id,refseq,gene,exon,strand) as per specification ([7d97f91](https://github.com/hydra-genetics/biomarker/commit/7d97f917b8f100c0a66f6354fd8d71a3c45966b9))

## [0.8.0](https://github.com/hydra-genetics/biomarker/compare/v0.7.0...v0.8.0) (2026-03-10)


### Features

* added fragle for ctDNA fraction estimation ([655cadc](https://github.com/hydra-genetics/biomarker/commit/655cadc969c2451694478c66a0dd9536a38d0c4d))
* added Fragle that estimates ctDNA fractions ([f708809](https://github.com/hydra-genetics/biomarker/commit/f70880936e2fe24eff2ac15543708fd77e99dcfb))


### Bug Fixes

* Fragle ([4dda7a7](https://github.com/hydra-genetics/biomarker/commit/4dda7a7fb77ca260738741933ae4ddbf82eda82b))
* rm extra directory in output ([130b453](https://github.com/hydra-genetics/biomarker/commit/130b453070ff651b5a9bba2d515629484bfae83f))
* update bin path ([c9d5295](https://github.com/hydra-genetics/biomarker/commit/c9d52957114f751b695c83e04cb291018a839020))
* update hydra version ([3155cf4](https://github.com/hydra-genetics/biomarker/commit/3155cf442a13bdb8750b96db25b83afffe5409c0))

## [0.7.0](https://github.com/hydra-genetics/biomarker/compare/v0.6.0...v0.7.0) (2025-09-15)


### Features

* added finaltoolkit rules interval-mds and interval-end-motifs ([76afe3f](https://github.com/hydra-genetics/biomarker/commit/76afe3f9e9ad9eb661ecfd99e27a63527425931e))
* Added fragmentomics end-motifs tool from Finaletoolkit ([e107f37](https://github.com/hydra-genetics/biomarker/commit/e107f373406154d8975a5efc97fdbf5cdf7c411c))
* Added fragmentomics mds tool from Finaletoolkit ([d10e3f7](https://github.com/hydra-genetics/biomarker/commit/d10e3f709def14909703b67dd610d5a3b335fcb2))
* Added fragmentomics tools from Finaletoolkit ([2f4d75a](https://github.com/hydra-genetics/biomarker/commit/2f4d75ad670107df62ab8963de9803d2b20a0b67))
* added rule finaletoolkit_frag_length_bins ([f483f8f](https://github.com/hydra-genetics/biomarker/commit/f483f8f414c0a5b7ad65c0067ffa6778c581581c))
* added rule fragmentomics_fragment_length_patient_score ([ab1808c](https://github.com/hydra-genetics/biomarker/commit/ab1808c9440116a0e6bc2ee850320e2867f6e6d8))


### Bug Fixes

* add temp on outputfile ([5c74c31](https://github.com/hydra-genetics/biomarker/commit/5c74c3192aa4ce4d3a5249d4b0390387edcee16e))
* added containers for new rules ([b48ae28](https://github.com/hydra-genetics/biomarker/commit/b48ae2885a973ece68cd960bb071882ff7b2a8b5))
* logging ([5ec6548](https://github.com/hydra-genetics/biomarker/commit/5ec65483611168d9fce2dad8d5f3ae35a7513ea3))
* module output files in hydra standard format ([87a4c24](https://github.com/hydra-genetics/biomarker/commit/87a4c2433abbd72692c55812dddfe98ec23aec13))

## [0.6.0](https://www.github.com/hydra-genetics/biomarker/compare/v0.5.0...v0.6.0) (2025-03-18)


### Features

* improved ctDNA tmb ([a48af38](https://www.github.com/hydra-genetics/biomarker/commit/a48af38e58ae13fec0d7fc5454e0cd09e0cc8667))

## [0.5.0](https://www.github.com/hydra-genetics/biomarker/compare/v0.4.1...v0.5.0) (2024-11-27)


### Features

* **msisensor_pro:** added possibility to filter the msi sites ([4922866](https://www.github.com/hydra-genetics/biomarker/commit/4922866adcd1ef1b18978be95f00974bdb0be422))


### Bug Fixes

* Update config.yaml ([afefc44](https://www.github.com/hydra-genetics/biomarker/commit/afefc443f0c975fb44d82af792978533a7f54d26))

### [0.4.1](https://www.github.com/hydra-genetics/biomarker/compare/v0.4.0...v0.4.1) (2024-11-18)


### Bug Fixes

* mv temp files to correctet folfer with correct prefix ([8a20b04](https://www.github.com/hydra-genetics/biomarker/commit/8a20b04189945abeaaa042eb7149c234d97e4c38))
* mv temp files to correctet folfer with correct prefix ([6911ed2](https://www.github.com/hydra-genetics/biomarker/commit/6911ed28344e78a18d34c1e6d941b01a11b4ebce))
* mv temp files to correctet folfer with correct prefix ([eecbaa3](https://www.github.com/hydra-genetics/biomarker/commit/eecbaa37e2849411d20a741024745e31481407b0))
* rm prefix parameter ([5b2fccd](https://www.github.com/hydra-genetics/biomarker/commit/5b2fccd82e92fbb6f8c058b0a79a612cdca98afc))


### Documentation

* update mkdocs rule plugin version ([e3b145a](https://www.github.com/hydra-genetics/biomarker/commit/e3b145af042d49fd9cd66def455c8112556e8955))

## [0.4.0](https://www.github.com/hydra-genetics/biomarker/compare/v0.3.1...v0.4.0) (2023-09-21)


### Features

* added tmb filtering option based on gene names ([74f5b17](https://www.github.com/hydra-genetics/biomarker/commit/74f5b176e8e45ec44d964b0e5a85a2ffe777ebe1))
* Update snakemake version in requirements.txt ([ae54542](https://www.github.com/hydra-genetics/biomarker/commit/ae54542b5004d830c20075e5c5dd6dfad7ff13fb))
* update snakemake version, allow range up to version 8 ([78d534b](https://www.github.com/hydra-genetics/biomarker/commit/78d534b32af81ae83f15acc803014fc2f97aeab2))


### Bug Fixes

* add missing file used by readthedocs ([2a10f91](https://www.github.com/hydra-genetics/biomarker/commit/2a10f912e9407ab5c96813707c879a7d4e97f084))


### Documentation

* biomarker readthedocs ([ff39d6f](https://www.github.com/hydra-genetics/biomarker/commit/ff39d6f5d609f797ceb5271bbc12aa8a8df7bb5f))
* rtd update ([07dd4c7](https://www.github.com/hydra-genetics/biomarker/commit/07dd4c7c3df8365fe96fd4c30349465586a1c38b))
* update rtd links ([dcb8aa8](https://www.github.com/hydra-genetics/biomarker/commit/dcb8aa811ebaba0cff539be8f1bf146c5fefd4a9))

### [0.3.1](https://www.github.com/hydra-genetics/biomarker/compare/v0.3.0...v0.3.1) (2023-04-26)


### Bug Fixes

* added newline between variants in the tmb report ([214d073](https://www.github.com/hydra-genetics/biomarker/commit/214d0736ef6a36759e22574500dc509c918841c0))

## [0.3.0](https://www.github.com/hydra-genetics/biomarker/compare/v0.2.0...v0.3.0) (2023-04-12)


### Features

* add working compatibility test ([ff774c7](https://www.github.com/hydra-genetics/biomarker/commit/ff774c7621f03e5d370285c9423070db466c25c5))
* added more config options for tmb ([00f231c](https://www.github.com/hydra-genetics/biomarker/commit/00f231cbd9d368eb36bb10708aba5d9fcf8e1da1))
* remove conda support and testing ([440a30e](https://www.github.com/hydra-genetics/biomarker/commit/440a30ea208b3ab1db4ba68014142b314c2408bc))


### Bug Fixes

* added missing germline filtering ([605b18f](https://www.github.com/hydra-genetics/biomarker/commit/605b18f387549865c1f6acfd1e96ad832745c037))
* config parameter name ([a1ddf5d](https://www.github.com/hydra-genetics/biomarker/commit/a1ddf5da55b527894df9c8916f3131030a44306d))
* make artifact and background configurable in rule ([1f5e818](https://www.github.com/hydra-genetics/biomarker/commit/1f5e818bcf23bbebe7be40a9e7aaa6042525f38f))
* **script:** input moved to params in tmb ([6eb92c1](https://www.github.com/hydra-genetics/biomarker/commit/6eb92c1f9dadc44a3e52af2da65e4359444bf371))


### Documentation

* update compatibility ([208d14b](https://www.github.com/hydra-genetics/biomarker/commit/208d14bcc74ef71c6ab0500ae22e01506199c847))
* update readme ([8dd13ba](https://www.github.com/hydra-genetics/biomarker/commit/8dd13bac56ed63e8fff6c0107c9d3241b3b2012d))
* Update workflow/schemas/config.schema.yaml ([83e82a3](https://www.github.com/hydra-genetics/biomarker/commit/83e82a3e787a4fba9102e290f13244d8e7e81000))
* Update workflow/schemas/config.schema.yaml ([09e7ad6](https://www.github.com/hydra-genetics/biomarker/commit/09e7ad6a962370558dfc80d115a991f34c45e3bb))
* Update workflow/schemas/config.schema.yaml ([6464c75](https://www.github.com/hydra-genetics/biomarker/commit/6464c75cff642cbd5c9795cd54ca1a5f4e7098fa))

## [0.2.0](https://www.github.com/hydra-genetics/biomarker/compare/v0.1.0...v0.2.0) (2023-01-27)


### Features

* added support for different purity cacluclations ([d8a138b](https://www.github.com/hydra-genetics/biomarker/commit/d8a138b1a945d8abd5ac6a332fa6f3b83b5874e3))
* run TMB without background runs calcualtions ([10feaeb](https://www.github.com/hydra-genetics/biomarker/commit/10feaeb0ec573d4b77ed22789ac3d638821f55fa))
* **script:** remove background run ([79387d1](https://www.github.com/hydra-genetics/biomarker/commit/79387d114faa5194f9815443a50fbfea396fc6ed))


### Bug Fixes

* updated test ([85e2f02](https://www.github.com/hydra-genetics/biomarker/commit/85e2f02b5670ed4a06a36a405c00fcd1b1d5f8c8))

## 0.1.0 (2022-10-27)


### Features

* add conventional-prs workflow ([c9ff680](https://www.github.com/hydra-genetics/biomarker/commit/c9ff6809a6c5c2c65231cc4cb4939e7d9e2fb589))
* Add resources to rules. ([ab0a928](https://www.github.com/hydra-genetics/biomarker/commit/ab0a928631f34be77a48ac3f19a12297e793695e))
* added gatk_cnv scarHRD scores ([9e55a7f](https://www.github.com/hydra-genetics/biomarker/commit/9e55a7fef20c06a7d67b3387f55eb17dd3eaef40))
* added optitype rule ([537bf2a](https://www.github.com/hydra-genetics/biomarker/commit/537bf2a0a7db877ce31ce207b91173bebb3654d9))
* added optitype support files ([f6b9493](https://www.github.com/hydra-genetics/biomarker/commit/f6b94939ae98503b4e07e195a805e7206b4a744b))
* added release-please workflow ([924a20b](https://www.github.com/hydra-genetics/biomarker/commit/924a20b1841aae103f56bb16446f51ac1ab79fe8))
* Added rule msisenor_pro and test files ([75f277f](https://www.github.com/hydra-genetics/biomarker/commit/75f277f774d4966e7e8d2c7f264d9276171f8096))
* added rule tmb ([cef60de](https://www.github.com/hydra-genetics/biomarker/commit/cef60deb99c7d58e2ab367fc8bde67656f763ac4))
* added scarhrd rule and schema ([c63b4a6](https://www.github.com/hydra-genetics/biomarker/commit/c63b4a6b6ffb746deff4f3f9b82a0409aaabbf62))
* added test data ([4cfa318](https://www.github.com/hydra-genetics/biomarker/commit/4cfa318ff1d93807356f9fa2b25682fdae034e01))
* Added unit tests for fix_scarhrd_output. Split scarhrd rule. Rm hrd rule. Fixed schemas. ([e4793e4](https://www.github.com/hydra-genetics/biomarker/commit/e4793e4ea1d4d1d1388a3093701c74b7034e9c26))
* make config.yaml location more flexible ([437ce23](https://www.github.com/hydra-genetics/biomarker/commit/437ce23e42f2b576c7e6d0dbed71e38471c7cd8f))
* make configfile/confgilefiles argument mandatory ([d97522c](https://www.github.com/hydra-genetics/biomarker/commit/d97522cb22591cf242d70c4f056eb9e391da53b0))
* New rule: hrd. Also fixed resources in biomarker ([067786a](https://www.github.com/hydra-genetics/biomarker/commit/067786adfafaa6382e031304bfbd69acd07956e6))
* New rule: tmb ([271461d](https://www.github.com/hydra-genetics/biomarker/commit/271461dd889449f559f1fc9ec021d0843e41d3a9))
* new vaf limit for TMB ([8af0692](https://www.github.com/hydra-genetics/biomarker/commit/8af06924249b856fa05c5bff98de0b0aa5eb27d9))
* remove mamba install from dry-run ([a5f6a47](https://www.github.com/hydra-genetics/biomarker/commit/a5f6a471670ad4beed858edb3b4dee0cab8af074))
* rm gatk_cnv + scarHRD ([d7a89c1](https://www.github.com/hydra-genetics/biomarker/commit/d7a89c100f564202deb6596c0aa4dd11a3c65710))
* **rule:** added rule for converting cnvkit output to scarhrd input ([aef3f60](https://www.github.com/hydra-genetics/biomarker/commit/aef3f608d336e9d8a8dd573fa3465610b96a0bfa))
* update snakemake-version ([d207c17](https://www.github.com/hydra-genetics/biomarker/commit/d207c17f229bbb17557b573102fe7f6f54bff894))
* update snakemake-version ([382de79](https://www.github.com/hydra-genetics/biomarker/commit/382de7950bb6062c504a6b8b5d9c86fc337e2eec))


### Bug Fixes

* adaption to alignment 0.1.0 ([cf4f53b](https://www.github.com/hydra-genetics/biomarker/commit/cf4f53b54ceeccb58ea7b128d582c2576ecc8a0e))
* add r libraries ([b51aaf5](https://www.github.com/hydra-genetics/biomarker/commit/b51aaf571505e893f64e8ec58152a81bff157569))
* bug ([0e662ec](https://www.github.com/hydra-genetics/biomarker/commit/0e662ec2adb87cee2a45348ec6a58e067d1a85f8))
* bugfix ([dab8086](https://www.github.com/hydra-genetics/biomarker/commit/dab808607e6b7eaf425d2cd98db46cae9b7c9ccd))
* change run column name to flowcell in units. ([a9e1ef1](https://www.github.com/hydra-genetics/biomarker/commit/a9e1ef1c65dcb497138aac3ac0e58b9c872d8f7f))
* change type from float to number ([a7fb7b9](https://www.github.com/hydra-genetics/biomarker/commit/a7fb7b94a1aacdc03e7f7e949d8ad63dfac8be20))
* fixing bug introduced by changing input file ([f3b0441](https://www.github.com/hydra-genetics/biomarker/commit/f3b04418f8fa7053a9f2578acbd25fd2bc1b2af9))
* Harmonization changes in config ([071219c](https://www.github.com/hydra-genetics/biomarker/commit/071219cda6ba4736d6fe3a07d35fc0d09769ac31))
* linting ([f646cf3](https://www.github.com/hydra-genetics/biomarker/commit/f646cf33ba25cd6327bc244212ea7951263680b0))
* new artifact file format ([f2e5873](https://www.github.com/hydra-genetics/biomarker/commit/f2e58737eaf1136ab37d25aa3aa46297501702e7))
* pycodestyle ([0b10182](https://www.github.com/hydra-genetics/biomarker/commit/0b101823e816df6e7a7a40f6113dd151d83bebb4))
* resources ([b944487](https://www.github.com/hydra-genetics/biomarker/commit/b9444870e89809e02aed997289e5b926097a2765))
* sample name ([4d25c3b](https://www.github.com/hydra-genetics/biomarker/commit/4d25c3b44b06ee1b5646ce4e73c1732a19741880))
* sample name ([5b98f95](https://www.github.com/hydra-genetics/biomarker/commit/5b98f957a65c7ad2e698ba4e146e67eafcaf27cc))
* snakefmt ([bcf93ab](https://www.github.com/hydra-genetics/biomarker/commit/bcf93abc99442ad7974bb0e33e0332e3ce42c58d))
* test fixes ([0f75f10](https://www.github.com/hydra-genetics/biomarker/commit/0f75f102d64105ae5af8696073b84983faaf267c))
* testfixes ([2ef6217](https://www.github.com/hydra-genetics/biomarker/commit/2ef62170000f9d7c4ba20f34e94e4d4f7f029985))
* testing ([8714da8](https://www.github.com/hydra-genetics/biomarker/commit/8714da8e3ac44efecfd34ed55137ee1732f11568))
* tmb uses the wrong input after move_annotation ([f0988f5](https://www.github.com/hydra-genetics/biomarker/commit/f0988f527b977251f9af55f0034287397a79fea5))
* use seqz parameter ([42f1517](https://www.github.com/hydra-genetics/biomarker/commit/42f1517e6bfac5fedab06e91d1a64d8c10577268))


### Documentation

* added todo and conda warning for scarhrd ([978a332](https://www.github.com/hydra-genetics/biomarker/commit/978a3320fd17b23ac56a225e037cc9f994805994))
* updated readme ([d951236](https://www.github.com/hydra-genetics/biomarker/commit/d951236b42cf6e2054ab2e041661370ec1b240bb))
