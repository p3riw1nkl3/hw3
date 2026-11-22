RNA-seq workflow

Snakemake pipeline that takes paired-end human RNA-seq reads (FASTQ), runs QC, aligns them to GRCh38 with HISAT2, quantifies with both featureCounts and kallisto, computes RNA-seq specific QC with RseQC, compares with deeptools and aggregates with MultiQC.



Reference:
Genome: Genome: reference/GRCh38.primary_assembly.genome.fa (GENCODE, GRCh38 primary assembly
Annotation:Genome: reference/gencode.v50.primary_assembly.annotation.gff3 (GENCODE v50)



Note: geneBody_coverage.py is very slow when on the full GENCODE transcript set, thus it was run on a deterministic subsample (every 65th line of genes.bed12). All other RSeQC modules use the full BED12.




How to run:
Requirements:
conda/mamba and Snakemake. Tool environments are created automatically from envs/*yaml with --use-conda

run.sh activates the conda environment and calls snakemake. If a run is interrupted, rerunning the same command resumes from unfinisjed jobs. If Snakemake locks a directory after a killed job, use snakemake --unlock

All tool logs are kept in results/logs/
