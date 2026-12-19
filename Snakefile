# paired-end RNA-seq pipeline

import pandas as pd

configfile: "config/config.yaml"

OUT    = config["outdir"]
THR    = config["threads"]
MEM    = config["mem_mb"]
RT     = config["runtime_min"]
PRM    = config["params"]
GENOME = config["genome_fasta"]
REF    = OUT + "/reference"

ANNOT = config["annotation"]
ANNOT_IS_GFF = config.get("annotation_format", "gtf").lower() in ("gff", "gff3")
GTF = REF + "/annotation.gtf" if ANNOT_IS_GFF else ANNOT

rule gff_to_gtf:
    input:  ANNOT
    output: REF + "/annotation.gtf"
    log:    OUT + "/logs/gff_to_gtf.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/kallisto.yaml"
    shell:  "gffread {input} -T -o {output} > {log} 2>&1"

# ---- mėginiai iš lentelės (sample, fq1, fq2) ----
samples = pd.read_csv(config["samples"], sep="\t", dtype=str).set_index("sample", drop=False)
SAMPLES = samples.index.tolist()

wildcard_constraints:
    sample="|".join(map(re.escape, SAMPLES)),
    mate="1|2"

def raw_fq(wc):
    return samples.loc[wc.sample, "fq" + wc.mate]

RSEQC_KINDS = ["bam_stat", "infer_experiment", "read_distribution",
               "geneBodyCoverage", "inner_distance_freq"]


# final result
rule all:
    default_target: True
    input:
        OUT + "/qc/multiqc/multiqc_report.html",
        OUT + "/counts/featurecounts.txt",
        expand(OUT + "/kallisto/{sample}/abundance.tsv", sample=SAMPLES),
        expand(OUT + "/rseqc/{sample}/{sample}.{kind}.txt", sample=SAMPLES, kind=RSEQC_KINDS),
        OUT + "/deeptools/correlation.png",
        OUT + "/deeptools/pca.png",


# read preprocesing
rule fastqc_raw:
    input:  raw_fq
    output:
        html=OUT + "/qc/fastqc_raw/{sample}_R{mate}_fastqc.html",
        zip=OUT + "/qc/fastqc_raw/{sample}_R{mate}_fastqc.zip"
    params: outdir=OUT + "/qc/fastqc_raw"
    log:    OUT + "/logs/fastqc_raw/{sample}_R{mate}.log"
    threads: THR["fastqc"]
    resources: mem_mb=MEM["fastqc"], runtime=RT["fastqc"]
    conda:  "envs/qc.yaml"
    shell:
        # nuoroda suvienodina failo vardą, kad išvesties pavadinimai nepriklausytų nuo originalaus kelio
        """
        tmp=$(mktemp -d)
        ln -s "$(readlink -f {input})" "$tmp/{wildcards.sample}_R{wildcards.mate}.fastq.gz"
        fastqc -t {threads} --outdir {params.outdir} "$tmp/{wildcards.sample}_R{wildcards.mate}.fastq.gz" > {log} 2>&1
        rm -rf "$tmp"
        """

rule trim:
    input:
        r1=lambda wc: samples.loc[wc.sample, "fq1"],
        r2=lambda wc: samples.loc[wc.sample, "fq2"]
    output:
        r1=OUT + "/trimmed/{sample}_R1.fastq.gz",
        r2=OUT + "/trimmed/{sample}_R2.fastq.gz",
        html=OUT + "/qc/fastp/{sample}.html",
        json=OUT + "/qc/fastp/{sample}.json"
    params: extra=PRM["fastp_extra"]
    log:    OUT + "/logs/fastp/{sample}.log"
    threads: THR["trim"]
    resources: mem_mb=MEM["trim"], runtime=RT["trim"]
    conda:  "envs/qc.yaml"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--detect_adapter_for_pe -w {threads} {params.extra} "
        "-h {output.html} -j {output.json} > {log} 2>&1"

rule fastqc_trimmed:
    input:  OUT + "/trimmed/{sample}_R{mate}.fastq.gz"
    output:
        html=OUT + "/qc/fastqc_trimmed/{sample}_R{mate}_fastqc.html",
        zip=OUT + "/qc/fastqc_trimmed/{sample}_R{mate}_fastqc.zip"
    params: outdir=OUT + "/qc/fastqc_trimmed"
    log:    OUT + "/logs/fastqc_trimmed/{sample}_R{mate}.log"
    threads: THR["fastqc"]
    resources: mem_mb=MEM["fastqc"], runtime=RT["fastqc"]
    conda:  "envs/qc.yaml"
    shell:  "fastqc -t {threads} --outdir {params.outdir} {input} > {log} 2>&1"


# alignment based quantification
rule hisat2_index:
    input:  GENOME
    output: multiext(REF + "/hisat2/genome", *[f".{i}.ht2" for i in range(1, 9)])
    params: prefix=REF + "/hisat2/genome"
    log:    OUT + "/logs/hisat2_index.log"
    threads: THR["hisat2_index"]
    resources: mem_mb=MEM["hisat2_index"], runtime=RT["hisat2_index"]
    conda:  "envs/align.yaml"
    shell:  "hisat2-build -p {threads} {input} {params.prefix} > {log} 2>&1"

rule align:
    input:
        r1=OUT + "/trimmed/{sample}_R1.fastq.gz",
        r2=OUT + "/trimmed/{sample}_R2.fastq.gz",
        idx=rules.hisat2_index.output
    output:
        bam=OUT + "/aligned/{sample}.bam",
        bai=OUT + "/aligned/{sample}.bam.bai"
    params:
        prefix=REF + "/hisat2/genome",
        extra=PRM["hisat2_extra"],
        sort_threads=PRM["samtools_sort_threads"]
    log:
        hisat2=OUT + "/logs/hisat2/{sample}.log", 
        sort=OUT + "/logs/samtools_sort/{sample}.log"
    threads: THR["align"]
    resources: mem_mb=MEM["align"], runtime=RT["align"]
    conda:  "envs/align.yaml"
    shell:
        "hisat2 -p {threads} -x {params.prefix} -1 {input.r1} -2 {input.r2} {params.extra} "
        "2> {log.hisat2} | samtools sort -@ {params.sort_threads} -o {output.bam} - 2> {log.sort} "
        "&& samtools index {output.bam}"

rule featurecounts:
    input:
        bams=expand(OUT + "/aligned/{sample}.bam", sample=SAMPLES),
        gtf=GTF
    output:
        counts=OUT + "/counts/featurecounts.txt",
        summary=OUT + "/counts/featurecounts.txt.summary"
    params:
        strand=PRM["featurecounts_strand"],
        feature=PRM["featurecounts_feature"],
        attr=PRM["featurecounts_attribute"]
    log:    OUT + "/logs/featurecounts.log"
    threads: THR["featurecounts"]
    resources: mem_mb=MEM["featurecounts"], runtime=RT["featurecounts"]
    conda:  "envs/align.yaml"
    shell:
        "featureCounts -T {threads} -p --countReadPairs -s {params.strand} "
        "-t {params.feature} -g {params.attr} -a {input.gtf} -o {output.counts} "
        "{input.bams} > {log} 2>&1"


# alignment free quantification
rule transcriptome:
    input:  fa=GENOME, gtf=GTF
    output: REF + "/transcripts.fa"
    log:    OUT + "/logs/gffread.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/kallisto.yaml"
    shell:  "gffread -w {output} -g {input.fa} {input.gtf} > {log} 2>&1"

rule kallisto_index:
    input:  REF + "/transcripts.fa"
    output: REF + "/kallisto.idx"
    log:    OUT + "/logs/kallisto_index.log"
    resources: mem_mb=MEM["kallisto_index"], runtime=RT["kallisto_index"]
    conda:  "envs/kallisto.yaml"
    shell:  "kallisto index -i {output} {input} > {log} 2>&1"

rule kallisto_quant:
    input:
        idx=REF + "/kallisto.idx",
        r1=OUT + "/trimmed/{sample}_R1.fastq.gz",
        r2=OUT + "/trimmed/{sample}_R2.fastq.gz"
    output:
        tsv=OUT + "/kallisto/{sample}/abundance.tsv",
        info=OUT + "/kallisto/{sample}/run_info.json"
    params: outdir=OUT + "/kallisto/{sample}", extra=PRM["kallisto_extra"]
    log:    OUT + "/logs/kallisto/{sample}.log"
    threads: THR["kallisto"]
    resources: mem_mb=MEM["kallisto"], runtime=RT["kallisto"]
    conda:  "envs/kallisto.yaml"
    shell:
        "kallisto quant -i {input.idx} -o {params.outdir} -t {threads} "
        "{params.extra} {input.r1} {input.r2} > {log} 2>&1"


# alignment quality assesment
rule bed12:
    input:  GTF
    output: REF + "/genes.bed12"
    params: gp=REF + "/genes.genePred"
    log:    OUT + "/logs/bed12.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/rseqc.yaml"
    shell:
        "(gtfToGenePred {input} {params.gp} && genePredToBed {params.gp} {output}) > {log} 2>&1"


rule rseqc_bam_stat:
    input:  OUT + "/aligned/{sample}.bam"
    output: OUT + "/rseqc/{sample}/{sample}.bam_stat.txt"
    log:    OUT + "/logs/rseqc/{sample}.bam_stat.log"
    resources: mem_mb=MEM["rseqc"], runtime=RT["rseqc"]
    conda:  "envs/rseqc.yaml"
    shell:  "bam_stat.py -i {input} > {output} 2> {log}"

rule rseqc_strandedness:
    input:  bam=OUT + "/aligned/{sample}.bam", bed=REF + "/genes.bed12"
    output: OUT + "/rseqc/{sample}/{sample}.infer_experiment.txt"
    log:    OUT + "/logs/rseqc/{sample}.infer_experiment.log"
    resources: mem_mb=MEM["rseqc"], runtime=RT["rseqc"]
    conda:  "envs/rseqc.yaml"
    shell:  "infer_experiment.py -r {input.bed} -i {input.bam} > {output} 2> {log}"

rule rseqc_read_distribution:
    input:  bam=OUT + "/aligned/{sample}.bam", bed=REF + "/genes.bed12"
    output: OUT + "/rseqc/{sample}/{sample}.read_distribution.txt"
    log:    OUT + "/logs/rseqc/{sample}.read_distribution.log"
    resources: mem_mb=MEM["rseqc"], runtime=RT["rseqc"]
    conda:  "envs/rseqc.yaml"
    shell:  "read_distribution.py -r {input.bed} -i {input.bam} > {output} 2> {log}"

rule rseqc_genebody_coverage:
    input:  bam=OUT + "/aligned/{sample}.bam", bai=OUT + "/aligned/{sample}.bam.bai",
            bed=REF + "/genes.sample.bed12"
    output: OUT + "/rseqc/{sample}/{sample}.geneBodyCoverage.txt"
    params: prefix=OUT + "/rseqc/{sample}/{sample}"
    log:    OUT + "/logs/rseqc/{sample}.geneBodyCoverage.log"
    resources: mem_mb=MEM["rseqc"], runtime=RT["rseqc"]
    conda:  "envs/rseqc.yaml"
    shell:  "geneBody_coverage.py -r {input.bed} -i {input.bam} -o {params.prefix} > {log} 2>&1"

rule rseqc_insert_size:
    input:  bam=OUT + "/aligned/{sample}.bam", bed=REF + "/genes.bed12"
    output: OUT + "/rseqc/{sample}/{sample}.inner_distance_freq.txt"
    params: prefix=OUT + "/rseqc/{sample}/{sample}"
    log:    OUT + "/logs/rseqc/{sample}.inner_distance.log"
    resources: mem_mb=MEM["rseqc"], runtime=RT["rseqc"]
    conda:  "envs/rseqc.yaml"
    shell:  "inner_distance.py -r {input.bed} -i {input.bam} -o {params.prefix} > {log} 2>&1"

rule deeptools_summary:
    input:
        bams=expand(OUT + "/aligned/{sample}.bam", sample=SAMPLES),
        bais=expand(OUT + "/aligned/{sample}.bam.bai", sample=SAMPLES)
    output: OUT + "/deeptools/readcounts.npz"
    log:    OUT + "/logs/deeptools_summary.log"
    threads: THR["deeptools"]
    resources: mem_mb=MEM["deeptools"], runtime=RT["deeptools"]
    conda:  "envs/deeptools.yaml"
    shell:  "multiBamSummary bins -b {input.bams} -o {output} -p {threads} > {log} 2>&1"

rule deeptools_correlation:
    input:  OUT + "/deeptools/readcounts.npz"
    output:
        png=OUT + "/deeptools/correlation.png",
        mat=OUT + "/deeptools/correlation.tsv"
    params: method=PRM["corr_method"]
    log:    OUT + "/logs/deeptools_correlation.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/deeptools.yaml"
    shell:
        "plotCorrelation -in {input} --corMethod {params.method} --whatToPlot heatmap "
        "--plotNumbers --outFileCorMatrix {output.mat} -o {output.png} > {log} 2>&1"

rule deeptools_pca:
    input:  OUT + "/deeptools/readcounts.npz"
    output: OUT + "/deeptools/pca.png"
    log:    OUT + "/logs/deeptools_pca.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/deeptools.yaml"
    shell:  "plotPCA -in {input} -o {output} > {log} 2>&1"


# general overview
rule multiqc:
    input:
        expand(OUT + "/qc/fastqc_raw/{sample}_R{mate}_fastqc.zip", sample=SAMPLES, mate=[1, 2]),
        expand(OUT + "/qc/fastqc_trimmed/{sample}_R{mate}_fastqc.zip", sample=SAMPLES, mate=[1, 2]),
        expand(OUT + "/qc/fastp/{sample}.json", sample=SAMPLES),
        expand(OUT + "/logs/hisat2/{sample}.log", sample=SAMPLES),
        expand(OUT + "/rseqc/{sample}/{sample}.{kind}.txt", sample=SAMPLES, kind=RSEQC_KINDS),
        expand(OUT + "/kallisto/{sample}/run_info.json", sample=SAMPLES),
        OUT + "/counts/featurecounts.txt.summary",
        cfg="config/multiqc.yaml"
    output: OUT + "/qc/multiqc/multiqc_report.html"
    params:
        outdir=OUT + "/qc/multiqc",
        dirs=" ".join(OUT + "/" + d for d in
                      ["qc/fastqc_raw", "qc/fastqc_trimmed", "qc/fastp", "logs/hisat2",
                       "rseqc", "logs/kallisto", "counts"])
    log:    OUT + "/logs/multiqc.log"
    resources: mem_mb=MEM["small"], runtime=RT["small"]
    conda:  "envs/qc.yaml"
    shell:  "multiqc -f -c {input.cfg} -o {params.outdir} -n multiqc_report.html {params.dirs} > {log} 2>&1"

rule bed12_sample:
    input:  REF + "/genes.bed12"
    output: REF + "/genes.sample.bed12"
    shell:  "awk 'NR % 65 == 0' {input} > {output}"

