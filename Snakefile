import glob

SAMPLES = ["SRR35571890", "SRR35571891", "SRR35571892", "SRR35571893", "SRR35571894"]


rule all:
    input:
        # Fastp report
        expand("results/fastp/{sample}.html", sample=SAMPLES),
        # FastQC
        expand("results/fastqc/{sample}_1_fastqc.html", sample=SAMPLES),
        expand("results/fastqc/{sample}_2_fastqc.html", sample=SAMPLES),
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


rule bbduk:
    input:
        infile1="raw_reads/{sample}_1.fastq.gz",
        infile2="raw_reads/{sample}_2.fastq.gz",
    output:
        outfile1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        outfile2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        singletons="results/bbduk/{sample}_s.bbduk.trim.fastq.gz",
    envmodules:
        "tools",
        "jdk/19",
        "bbmap/38.90",
    threads: 10
    resources:
        mem_gb=40,
    params:
        minlength=50,
        time="results/bbduk/time.{sample}.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} bbduk.sh in={input.infile1} in2={input.infile2} out={output.outfile1} out2={output.outfile2} outs={output.singletons} threads={threads} minlength={params.minlength} k=19 kmin=11 ktrim=r qtrim=r trimq=20 minlength=50 overwrite=t tbo ziplevel=6 ref=/home/projects/co_23260/data/adaptors/adaptors.fa
        """


rule fastp:
    input:
        infile1="raw_reads/{sample}_1.fastq.gz",
        infile2="raw_reads/{sample}_2.fastq.gz",
    output:
        out="results/fastp/{sample}_1.fastp.trim.fastq.gz",
        out2="results/fastp/{sample}_2.fastp.trim.fastq.gz",
        outs="results/fastp/{sample}_s.fastp.trim.fastq.gz",
        html="results/fastp/{sample}.html",
        json="results/fastp/{sample}.json",
    envmodules:
        "tools",
        "fastp/0.23.2",
    threads: 10
    resources:
        mem_gb=20,
    params:
        minlength=50,
        outm="results/fastp/{sample}_m.fastp.trim.fastq.gz",
        time="results/fastp/time.{sample}.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} fastp -i {input.infile1} -I {input.infile2} -o {output.out} -O {output.out2} --merge --merged_out {params.outm} --unpaired1 {output.outs} --unpaired2 {output.outs} --thread {threads} --average_qual 20 --length_required {params.minlength} --cut_tail -h {output.html} -j {output.json} --overlap_diff_limit 1 --detect_adapter_for_pe
        cat {params.outm} >>{output.outs}
        rm {params.outm}
        """


rule fastqc:
    input:
        "raw_reads/{sample}_1.fastq.gz",
        "raw_reads/{sample}_2.fastq.gz",
        "results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        "results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        "results/bbduk/{sample}_s.bbduk.trim.fastq.gz",
        "results/fastp/{sample}_1.fastp.trim.fastq.gz",
        "results/fastp/{sample}_2.fastp.trim.fastq.gz",
        "results/fastp/{sample}_s.fastp.trim.fastq.gz",
    output:
        "results/fastqc/{sample}_1_fastqc.html",
        "results/fastqc/{sample}_2_fastqc.html",
    envmodules:
        "tools",
        "perl/5.30.2",
        "jdk/19",
        "fastqc/0.11.9",
    threads: 10
    resources:
        mem_gb=10,
    params:
        outdir="results/fastqc",
        time="results/fastqc/time.{sample}.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} fastqc --threads {threads} -o {params.outdir} {input}
        """


rule kraken:
    input:
        in1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        in2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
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
        /usr/bin/time -v -o {params.time} kraken --gzip-compressed --fastq-input --threads {threads} --db {params.db} --output {output.out} --paired {input.in1} {input.in2}
        kraken-report -db {params.db} {output.out} >{output.report}
        """


rule kraken2:
    input:
        in1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        in2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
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
        /usr/bin/time -v -o {params.time} kraken2 --report {output.report} --gzip-compressed --threads {threads} --db {params.db} --output {output.out} --paired {input.in1} {input.in2}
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
        /usr/bin/time -v -o {params.time} bracken -d {params.db} -i {input.inp} -o {output.out} -w {output.report} -r 150 -l S -t 10 >{output.summary}
        """


rule kma_resfinder:
    input:
        R1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        R2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        S="results/bbduk/{sample}_s.bbduk.trim.fastq.gz",
    output:
        "results/kma_resfinder/{sample}/{sample}.mapstat",
    resources:
        mem_gb=10,
    params:
        outdir="results/kma_resfinder/{sample}/{sample}",
        time="results/kma_resfinder/time.{sample}.log",
        db="/home/projects/co_23260/data/groups/group_11/databases/resfinder_db/ResFinder",
        threads=1,
        kma="/home/people/berluk/bin/kma",
    shell:
        """
        /usr/bin/time -v -o {params.time} {params.kma} -ipe {input.R1} {input.R2} -i {input.S} -t_db {params.db} -o {params.outdir} -ef -reassign -ill -t {params.threads}
        """


rule kma_silva:
    input:
        R1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        R2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        S="results/bbduk/{sample}_s.bbduk.trim.fastq.gz",
    output:
        "results/kma_silva/{sample}/{sample}.mapstat",
    resources:
        mem_gb=60,
    params:
        outdir="results/kma_silva/{sample}/{sample}",
        time="results/kma_silva/time.{sample}.log",
        db="/home/projects/co_23260/data/databases/kma_silva_v138/Silva_20200116",
        threads=12,
        kma="/home/people/berluk/bin/kma",
    shell:
        """
        /usr/bin/time -v -o {params.time} {params.kma} -ipe {input.R1} {input.R2} -i {input.S} -t_db {params.db} -o {params.outdir} -ef -reassign -ill -t {params.threads} -mem_mode
        """


rule assembly:
    input:
        in1="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        in2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        singletons="results/bbduk/{sample}_s.bbduk.trim.fastq.gz",
    output:
        "results/assembly/{sample}/scaffolds.fasta",
    envmodules:
        "tools",
        "anaconda3/2025.06-1",
        "spades/4.0.0",
    threads: 40
    resources:
        mem_gb=180,
    params:
        outdir="results/assembly/{sample}",
        time="results/assembly/{sample}/time.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} metaspades.py -t {threads} -1 {input.in1} -2 {input.in2} -s {input.singletons} -k 27,47,67,87,107,127 --memory {resources.mem_gb} -o {params.outdir}
        """


rule rename:
    input:
        infile="results/assembly/{sample}/scaffolds.fasta",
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
        infile="results/bbduk/{sample}_1.bbduk.trim.fastq.gz",
        infile2="results/bbduk/{sample}_2.bbduk.trim.fastq.gz",
        ref="results/assembly/{sample}/{sample}_scaffolds_gt1000bp.fa",
    output:
        sam="results/bbmap/{sample}_mapped.sam",
    envmodules:
        "tools",
        "jdk/19",
        "bbmap/38.90",
    threads: 20
    resources:
        mem_gb=90,
    params:
        time="results/bbmap/{sample}_time.log",
    shell:
        """
        /usr/bin/time -v -o {params.time} bbmap.sh in={input.infile} in2={input.infile2} minid=0.90 threads={threads} ref={input.ref} outm={output.sam} overwrite=t nodisk=t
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
        indir=expand("results/metabat2/{sample}", sample=SAMPLES),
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
