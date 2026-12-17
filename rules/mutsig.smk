# =============================================================================
# Mutational signatures (MutationalPatterns, Bioconductor) - course slides 9-11
#   PASS VCF -> 96-channel matrix -> default + strict COSMIC v3.2 fit
#            -> top-2 signature profiles -> bootstrapped strict fit
#
# AD2881 : PASS VCF from rules/prioritization.smk (WGS, head and neck cancer)
#          = the sample used in the exercise
# HCC1395: optional (exome, chr6 + chr17 only -> few SNVs, fits are unreliable)
#
# Must be included after rules/prioritization.smk (uses PRIO and AD2881_VCF).

SIG = f"{ANNOTATION}/signatures"

SIG_VCFS = {}
if AD2881_VCF:
    SIG_VCFS["AD2881"] = f"{PRIO}/AD2881_PASS.vcf.gz"
if config.get("signatures_include_hcc1395", False):
    SIG_VCFS["HCC1395"] = f"{VARIANTS}/somatic.filtered.PASS.vcf.gz"

SIG_SAMPLES = list(SIG_VCFS)


rule mutational_signatures:
    input:
        vcf = lambda wc: SIG_VCFS[wc.sample],
    output:
        matrix = f"{SIG}/{{sample}}_mut_matrix.tsv",
        profile = f"{SIG}/{{sample}}_01_96_profile.png",
        contribution = f"{SIG}/{{sample}}_02_contribution_default_vs_strict.png",
        reconstructed_default = f"{SIG}/{{sample}}_03_reconstructed_default.png",
        reconstructed_strict = f"{SIG}/{{sample}}_04_reconstructed_strict.png",
        top2 = f"{SIG}/{{sample}}_05_top2_strict_signatures.png",
        bootstrap = f"{SIG}/{{sample}}_06_bootstrap_strict.png",
        contrib_tsv = f"{SIG}/{{sample}}_signature_contribution.tsv",
        comparison = f"{SIG}/{{sample}}_fit_comparison.tsv",
        bootstrap_tsv = f"{SIG}/{{sample}}_bootstrap_contribution.tsv",
    params:
        genome = "BSgenome.Hsapiens.UCSC.hg38",
        cosmic_genome = "GRCh38",
        max_delta = 0.004,   # strict fit: drop signatures that improve cosine sim by < this
        n_boots = 100,
        seed = 42,
    wildcard_constraints:
        sample = "|".join(SIG_SAMPLES) if SIG_SAMPLES else "NONE"
    log:
        "logs/signatures/{sample}.log"
    threads: 1
    resources:
        mem_mb = 8000,
        runtime = 60
    conda:
        "../envs/mutsig.yaml"
    script:
        "../scripts/mutsig.R"