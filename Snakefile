SAMPLES = ["SRR35571890", "SRR35571891", "SRR35571892", "SRR35571893", "SRR35571894"]


rule all:
    input:
        # fastplong report
        expand("results/fastplong/{sample}.html", sample=SAMPLES),
        # NanoPlot
        expand(
            "results/nanoplot/{sample}/{sample}_NanoPlot-report.html", sample=SAMPLES
        ),
        # Kraken
        expand("results/kraken/{sample}_kraken.out", sample=SAMPLES),
        expand("results/kraken2/{sample}_kraken2.out", sample=SAMPLES),
        expand("results/kraken2/{sample}_kraken2.report", sample=SAMPLES),
        # Bracken
        expand("results/bracken/{sample}_bracken.S.out", sample=SAMPLES),
        expand("results/bracken/{sample}_bracken.S.report", sample=SAMPLES),
        expand("results/bracken/{sample}_bracken.S.summary", sample=SAMPLES),
        # KMA
        expand("results/kma_resfinder/{sample}/{sample}.mapstat", sample=SAMPLES),
        expand("results/kma_silva/{sample}/{sample}.mapstat", sample=SAMPLES),
        # MetaBAT2
        expand(
            "results/metabat2/{sample}/{sample}_scaffolds_gt1000bp.bin", sample=SAMPLES
        ),
        # GTDB-tk
        "results/gtdbtk/classify.done",
        # slitherFlow
        "results/pipeline_map.png",


# Replaces bbduk + fastp
rule fastplong:
    input:
        infile1="raw_reads/{sample}.fastq",
        adapters="pacbio_adapters.fa",
    output:
        out="results/fastplong/{sample}.fastplong.trim.fastq.gz",
        html="results/fastplong/{sample}.html",
        json="results/fastplong/{sample}.json",
    conda:
        "envs/fastplong.yaml"
    threads: 10
    resources:
        mem_gb=20,
    params:
        minlength=1000,
        time="results/fastplong/time.{sample}.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} fastplong -i {input.infile1} -o {output.out} -a {input.adapters} --thread {threads} --mean_qual 20 --length_required {params.minlength} -h {output.html} -j {output.json}
        """


# Replaces FastQC
rule nanoplot:
    input:
        "raw_reads/{sample}.fastq",
    output:
        "results/nanoplot/{sample}/{sample}_NanoPlot-report.html",
    envmodules:
        "tools",
        "nanoplot/1.47.1",
    threads: 10
    resources:
        mem_gb=10,
    params:
        outdir="results/nanoplot/{sample}",
        time="results/nanoplot/time.{sample}.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} NanoPlot --fastq {input} -t {threads} -o {params.outdir} -p {wildcards.sample}_ --N50 --loglength
        """


rule kraken:
    input:
        in0="results/fastplong/{sample}.fastplong.trim.fastq.gz",
    output:
        out="results/kraken/{sample}_kraken.out",
        report="results/kraken/{sample}_kraken.report",
    envmodules:
        "tools",
        "kraken/1.1",
    threads: 8
    resources:
        mem_gb=30,
    params:
        time="results/kraken/time.{sample}.log",
        db="/home/projects/co_23260/data/databases/minikraken_20171013_4GB",
    shell:
        """
        /usr/bin/time -v -o {params.time} kraken --gzip-compressed --fastq-input --threads {threads} --db {params.db} --output {output.out} {input.in0}
        kraken-report -db {params.db} {output.out} >{output.report}
        """


rule kraken2:
    input:
        in0="results/fastplong/{sample}.fastplong.trim.fastq.gz",
    output:
        out="results/kraken2/{sample}_kraken2.out",
        report="results/kraken2/{sample}_kraken2.report",
    envmodules:
        "tools",
        "kraken2/20231104",
    threads: 8
    resources:
        mem_gb=62,
    params:
        time="results/kraken2/time.{sample}.log",
        db="/home/projects/co_23260/data/databases/minikraken2_v2_8GB_201904_UPDATE",
    shell:
        """
        /usr/bin/time -v -o {params.time} kraken2 --report {output.report} --gzip-compressed --threads {threads} --db {params.db} --output {output.out} {input.in0}
        """


rule bracken:
    input:
        inp="results/kraken2/{sample}_kraken2.report",
    output:
        out="results/bracken/{sample}_bracken.S.out",
        report="results/bracken/{sample}_bracken.S.report",
        summary="results/bracken/{sample}_bracken.S.summary",
    envmodules:
        "tools",
        "bracken/3.1",
    params:
        time="results/bracken/time.{sample}.log",
        db="/home/projects/co_23260/data/databases/minikraken2_v2_8GB_201904_UPDATE",
    shell:
        """
        /usr/bin/time -v -o {params.time} bracken -d {params.db} -i {input.inp} -o {output.out} -w {output.report} -r 200 -l S -t 10 >{output.summary}
        """


rule kma_resfinder:
    input:
        U="results/fastplong/{sample}.fastplong.trim.fastq.gz",
    output:
        "results/kma_resfinder/{sample}/{sample}.mapstat",
    threads: 8
    resources:
        mem_gb=10,
    params:
        outdir="results/kma_resfinder/{sample}/{sample}",
        time="results/kma_resfinder/time.{sample}.log",
        db="/home/projects/co_23260/data/groups/group_11/databases/resfinder_db/ResFinder",
    shell:
        """
        /usr/bin/time -v -o {params.time} kma -i {input.U} -t_db {params.db} -o {params.outdir} -ef -reassign -ont -t {threads}
        """


rule kma_silva:
    input:
        U="results/fastplong/{sample}.fastplong.trim.fastq.gz",
    output:
        "results/kma_silva/{sample}/{sample}.mapstat",
    threads: 12
    resources:
        mem_gb=60,
    params:
        outdir="results/kma_silva/{sample}/{sample}",
        time="results/kma_silva/time.{sample}.log",
        db="/home/projects/co_23260/data/databases/kma_silva_v138/Silva_20200116",
        kma="/home/people/berluk/bin/kma",
    shell:
        """
        /usr/bin/time -v -o {params.time} {params.kma} -i {input.U} -t_db {params.db} -o {params.outdir} -ef -reassign -ont -t {threads} -mem_mode
        """


rule assembly:
    input:
        in0="results/fastplong/{sample}.fastplong.trim.fastq.gz",
    output:
        "results/assembly/{sample}/contigs.fasta.gz",
    conda:
        "envs/metamdbg.yaml"
    threads: 20
    resources:
        mem_gb=60,
    params:
        outdir="results/assembly/{sample}",
        time="results/assembly/{sample}/time.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} metaMDBG asm --out-dir {params.outdir} --in-hifi {input.in0} --threads {threads}
        """


rule rename:
    input:
        infile="results/assembly/{sample}/contigs.fasta.gz",
    output:
        outfile="results/assembly/{sample}/{sample}_scaffolds_gt1000bp.fa",
    envmodules:
        "tools",
        "jdk/19",
        "bbmap/38.90",
    params:
        time="results/assembly/{sample}/time_rename.log",
        pfx="{sample}",
    shell:
        """
        /usr/bin/time -v -o {params.time} rename.sh ow=t fastawrap=60 minscaf=1000 prefix={params.pfx} addprefix=t in={input.infile} out={output.outfile}
        """


rule bbmap:
    input:
        infile="results/fastplong/{sample}.fastplong.trim.fastq.gz",
        ref="results/assembly/{sample}/{sample}_scaffolds_gt1000bp.fa",
    output:
        sam="results/bbmap/{sample}_mapped.sam",
    envmodules:
        "tools",
        "minimap2/2.31r1302",
    threads: 20
    resources:
        mem_gb=90,
    params:
        time="results/bbmap/{sample}_time.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} minimap2 -ax map-hifi -I 8G -t {threads} {input.ref} {input.infile} >{output.sam}
        """


rule samtools:
    input:
        sam="results/bbmap/{sample}_mapped.sam",
    output:
        sort="results/bbmap/{sample}_mapped.sort.bam",
    envmodules:
        "tools",
        "samtools/1.20",
    threads: 3
    resources:
        mem_gb=60,
    shell:
        """
        samtools view -bSh1 {input.sam} | samtools sort -m 20G -@ 3 >{output.sort}
        """


rule jgi_summarize:
    input:
        sort="results/bbmap/{sample}_mapped.sort.bam",
    output:
        depth="results/bbmap/{sample}_depth.txt",
    envmodules:
        "ngs",
        "tools",
        "perl/5.24.0",
        "metabat/2.12.1",
        "samtools/1.9",
        "java/1.8.0",
        "bbmap/36.49",
    shell:
        """
        jgi_summarize_bam_contig_depths {input.sort} --outputDepth {output.depth}
        """


rule metabat2:
    input:
        contigs="results/assembly/{sample}/{sample}_scaffolds_gt1000bp.fa",
        depth="results/bbmap/{sample}_depth.txt",
    output:
        out="results/metabat2/{sample}/{sample}_scaffolds_gt1000bp.bin",
    envmodules:
        "tools",
        "metabat/2.17",
    threads: 3
    params:
        time="results/metabat2/{sample}/time.log",
        min_con="1500",
    shell:
        """
        /usr/bin/time -v -o {params.time} metabat -t {threads} -m {params.min_con} --saveCls -i {input.contigs} -a {input.depth} -o {output.out}
        """


rule checkm2:
    input:
        indir=expand(
            "results/metabat2/{sample}/{sample}_scaffolds_gt1000bp.bin", sample=SAMPLES
        ),
    output:
        outfile="results/checkm/quality_report.tsv",
    envmodules:
        "tools",
        "anaconda3/2023.09-0",
        "checkm2/1.0.2",
    threads: 40
    params:
        outdir="results/checkm",
        indir="results/all_bins",
        database="/home/projects/co_23260/data/databases/CheckM2_database/uniref100.KO.1.dmnd",
    shell:
        """
        mkdir -p {params.indir}
        ln -sf $(pwd)/results/metabat2/*/*.fa {params.indir}
        checkm2 predict -x fa -i {params.indir} -o {params.outdir} -t {threads} --database_path {params.database}
        """


rule make_drep_fofn:
    input:
        flag="results/checkm/quality_report.tsv",
    output:
        outfile="results/checkm/all_bin_list.txt",
    shell:
        """
        mkdir -p results/drep
        ls -1 $(pwd)/results/all_bins/*.fa >{output.outfile}
        """


rule drep_quality_table:
    input:
        infile="results/checkm/quality_report.tsv",
    output:
        outfile="results/checkm/edited_quality_report.txt",
    envmodules:
        "tools",
        "anaconda3/2025.06-1",
        "mash/2.3",
        "fastani/1.34",
        "prodigal/2.6.3",
    params:
        script="/home/projects/co_23260/apps/edit_checkm2_results.py",
    shell:
        """
        python3 {params.script} {input.infile}
        mv edited_quality_report.txt {output.outfile}
        """


rule dRep:
    input:
        infile1="results/checkm/all_bin_list.txt",
        infile2="results/checkm/edited_quality_report.txt",
    output:
        outdir=directory("results/drep"),
        flag="results/drep/drep.done",
    envmodules:
        "tools",
        "anaconda3/2025.06-1",
        "fastani/1.34",
        "skani/0.3.2",
    threads: 40
    shell:
        """
        mkdir -p {output.outdir}
        dRep dereplicate {output.outdir} -g {input.infile1} -p {threads} -pa 0.9 -sa 0.95 -comp 50 -con 10 --genomeInfo {input.infile2}
        touch {output.flag}
        """


rule gtdb_tk:
    input:
        infile="results/drep/drep.done",
    output:
        flag="results/gtdbtk/classify.done",
    envmodules:
        "tools",
        "gtdbtk/2.1.1",
    threads: 40
    params:
        outdir="results/gtdbtk",
        indir="results/drep/dereplicated_genomes/",
    shell:
        """
        gtdbtk classify_wf --genome_dir {params.indir} --out_dir {params.outdir} --extension fa --cpus {threads}
        touch {output.flag}
        """


rule pipeline_map:
    input:
        workflow.snakefile,
    output:
        svg="results/pipeline_map.svg",
        png="results/pipeline_map.png",
    conda:
        "envs/slitherflow.yaml"
    params:
        snakemake=__import__("shutil").which("snakemake") or "snakemake",
    shell:
        """
        slitherflow auto . --snakemake {params.snakemake} -o {output.svg} --png --overwrite-spec -- -s {input}
        """
