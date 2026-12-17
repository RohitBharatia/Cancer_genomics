configfile: "config/config.yaml"

SAMPLES = config["samples"]
DATA = config["data_dir"]
QC = config["quality_control"]
TRIMMED = config["trimmed"]
ALIGN = config["align"]
REF = config["reference"]
KNOWN_SITES = config["known_sites"]
KNOWN_INDELS = config["known_indels"]
CALIBRATION = config["calibration"]
VARIANTS = config["VARIANTS"]
ANNOTATION = config["annotation"]
CLINVAR = config["clinvar"]
VEP_CACHE = config["vep_cache"]
VEP_CACHE_VERSION = config["vep_cache_version"]


# Order follows the pipeline. mutsig.smk must come after prioritization.smk
# (uses PRIO and AD2881_VCF), bam_qc.smk after quality_calibration.smk.
include: "rules/qc.smk"                    # FastQC, fastp, MultiQC
include: "rules/readalign_bam.smk"         # bwa-mem2, sort, index, flagstat
include: "rules/quality_calibration.smk"   # MarkDuplicates, metrics, BQSR
include: "rules/bam_qc.smk"                # header, flagstat, HsMetrics, final MultiQC
include: "rules/variant_calling.smk"       # Mutect2, FilterMutectCalls, PASS
include: "rules/annotation.smk"            # VEP, filter_vep, summary, plots
include: "rules/prioritization.smk"        # AD2881 + prioritization reports
include: "rules/mutsig.smk"                # mutational signatures


rule all:
    default_target: True
    input:
        # 1. Alignment
        expand(f"{ALIGN}/{{sample}}.sorted.bam", sample=SAMPLES),
        expand(f"{ALIGN}/{{sample}}.sorted.bam.bai", sample=SAMPLES),
        expand(f"{ALIGN}/stats/{{sample}}.flagstat.txt", sample=SAMPLES),

        # 2. BAM processing + calibration
        expand(f"{CALIBRATION}/BQSR/{{sample}}_bqsr.bam", sample=SAMPLES),
        expand(f"{CALIBRATION}/BQSR/{{sample}}_bqsr.bam.bai", sample=SAMPLES),
        f"{CALIBRATION}/multiqc/multiqc_report.html",

        # 3. BAM QC (flagstat, HsMetrics, final MultiQC)
        f"{BAMQC}/multiqc/multiqc_report.html",

        # 4. Somatic variant calling
        f"{VARIANTS}/somatic.filtered.vcf.gz",
        f"{VARIANTS}/filter_summary.txt",

        # 5. Annotation (HCC1395)
        f"{ANNOTATION}/chr6chr17_mutect2_annotated_with_clinVar_filtered.txt",
        f"{ANNOTATION}/summary.txt",
        expand(
            f"{ANNOTATION}/plots/{{plot}}.png",
            plot=[
                "01_consequences",
                "02_consequences_by_chr",
                "03_consequences_by_impact",
                "04_consequences_by_impact_chr",
                "05_variant_classes",
                "06_biotypes",
            ],
        ),

        # 6. Prioritization reports (HCC1395, AD2881)
        expand(f"{PRIO}/{{sample}}_report.html", sample=REPORT_SAMPLES),

        # 7. Mutational signatures (one rule run produces all plots and tables)
        expand(f"{SIG}/{{sample}}_fit_comparison.tsv", sample=SIG_SAMPLES),