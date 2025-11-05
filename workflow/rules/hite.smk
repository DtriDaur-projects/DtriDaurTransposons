
rule hite:
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        rundir = directory("results/hite/run/{species}"),
        low_conf = "results/hite/{species}/low_confident_TE.cons.fa",
        hi_conf = "results/hite/{species}/confident_TE.cons.fa",
        all_cons = "results/hite/{species}/all_TE.fa",
    singularity:
        config.get("HITE_CONTAINER")
    resources:
        runtime=lambda wc, input: max(120,90*((os.path.getsize(input.fa)/1e6)/100)),
        mem_mb=lambda wc, input: min(int(380*(os.path.getsize(input.fa)/1e6)),256000),
        cpus_per_task=64
    threads:
        64
    log:
        "results/logs/hite/{species}.log"
    shell:
        """
        mkdir -p {output.rundir}
        mkdir -p {output.rundir}_tmp
        python /HiTE/main.py --genome {input.fa} \
            --thread {threads} \
            --plant 0 \
            --domain 1 \
            --out_dir {output.rundir} \
            --work_dir {output.rundir}_tmp &> {log} &&
        cp {output.rundir}/low_confident_TE.cons.fa {output.low_conf} &&
        cp {output.rundir}/confident_TE.cons.fa {output.hi_conf} &&
        cp {output.rundir}/all_TE.fa {output.all_cons} &&
        rm -r {output.rundir}_tmp &&
        rm -r {output.rundir}/*
        """

rule hite_repeatmasker:
    input:
        repeats = rules.hite.output.all_cons,
        fasta = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        fasta = temp('results/hite/{species}/repeatmasker/genome.fasta'), 
        cat = temp('results/hite/{species}/repeatmasker/genome.fasta.cat.gz'),
        masked = 'results/hite/{species}/repeatmasker/genome.fasta.masked',
        out = 'results/hite/{species}/repeatmasker/genome.fasta.out',
        gff = 'results/hite/{species}/repeatmasker/genome.fasta.out.gff',
        tbl = 'results/hite/{species}/repeatmasker/genome.fasta.tbl',
        xm = 'results/hite/{species}/repeatmasker/genome.fasta.out.xm',
        align = 'results/hite/{species}/repeatmasker/genome.fasta.align',
    threads:
        16
    params:
        odir = "results/hite/{species}/repeatmasker/",
        rpm_sens = "-s"
    singularity:
        config.get("REPEATMASKER_CONTAINER")
    resources:
        mem_mb=128000,
        cpus_per_task=16*4, # rpm will run 12 rmblast jobs, each taking 4 cores
        runtime=lambda wc, input: max(280,180*((os.path.getsize(input.fasta)/1e6)/100)),
        #runtime=240,
    shadow: "minimal"
    log:
        "results/logs/hite-repeatmasker/{species}.log"
    shell:
        """
        cp {input.fasta} {output.fasta}
        mkdir -p {params.odir}
        RepeatMasker -engine ncbi -pa {threads} {params.rpm_sens} \
            -lib {input.repeats} -gff \
            -dir {params.odir} \
            -a \
            -xm \
            -excln \
            {output.fasta} &> {log}
        """

rule hite_rmout2fasta:
    input:
        out=rules.hite_repeatmasker.output.out,
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        fa = "results/hite/{species}/repeatmasker/{species}_insertions.fasta",
        tmpout = temp("results/hite/{species}/repeatmasker/tmp_{species}_insertions.out")
    singularity:
        config.get("REPEATMASKER_CONTAINER")
    resources:
        mem_mb=12000,
        cpus_per_task=2, # rpm will run 12 rmblast jobs, each taking 4 cores
        runtime=lambda wc, input: max(240,90*((os.path.getsize(input.fa)/1e6)/100)),
    log:
        "results/logs/hite_repeatmasker_rmout2fasta/{species}.log"
    shell:
        """
        grep -v Simple_repeat {input.out} > {output.tmpout}
        PERL5LIB=/usr/local/share/RepeatMasker rmOut2Fasta.pl -fasta {input.fa} -out {output.tmpout} > {output.fa} 2> {log}
        """

rule hite_recalc_divergence:
    input:
        aln = rules.hite_repeatmasker.output.align,
    output:
        summary = "results/hite/{species}/repeatmasker-reformat/{species}.divsum.txt",
        aln = "results/hite/{species}/repeatmasker-reformat/{species}.kimura.align"
    singularity:
        config.get("REPEATMASKER_CONTAINER")
    params:
        cpg="-noCpGMod"
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=lambda wc, input: max(200,10*((os.path.getsize(input.aln)/1e6)/100)),
    log:
        "results/logs/hite_repeatmasker_recalculate_divergence/{species}.log"
    shell:
        """
        PERL5LIB=/usr/local/share/RepeatMasker calcDivergenceFromAlign.pl -s {output.summary} -a {output.aln} {params.cpg} {input.aln} &> {log}
        """

rule hite_parserm_script_summary:
    """
    the copying and cd'ing is a hacky way to get the script to recognize the genome file based on name
    """
    input:
        aln = rules.hite_recalc_divergence.output.aln,
        cons = rules.hite.output.all_cons,
        genome = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    params:
        script = config.get("PARSINGREPEATMASKER")
    shadow: "minimal" #must have shadow to avoid clogging project dir
    resources:
        mem_mb=40000,
        cpus_per_task=1,
        runtime=lambda wc, input: min(max(200,60*((os.path.getsize(input.aln)/1e6)/100)),60*120),
    log:
        "results/logs/hite_parserm_script_summary/{species}.log"
    output:
        tab = "results/hite/{species}/repeatmasker-reformat/{species}.all-repeats.tsv",
        summary = "results/hite/{species}/repeatmasker-reformat/{species}.summary.txt",
        cons = temp("results/hite/{species}/repeatmasker-reformat/tmp_{species}.cons.fa"),
        genome = temp("results/hite/{species}/repeatmasker-reformat/{species}.kimura.fa")
    shell:
        """
        LOGPATH=$(realpath {log})
        cp {input.genome} {output.genome}
        cp {input.cons} {output.cons}
        cd $(dirname {output.tab})
        {params.script} -i $(basename {input.aln}) -p -r $(basename {output.cons}) -f &> $LOGPATH
        cp $(basename {input.aln}).parseRM.all-repeats.tab $(basename {output.tab})
        cp $(basename {input.aln}).parseRM.summary.tab $(basename {output.summary})
        """

rule hite_parserm_script_landscape:
    """
    the copying and cd'ing is a hacky way to get the script to recognize the genome file based on name
    """
    input:
        aln = rules.hite_recalc_divergence.output.aln,
        cons = rules.hite.output.all_cons,
    params:
        script = config.get("PARSINGREPEATMASKER")
    shadow: "minimal" #must have shadow to avoid clogging project dir
    resources:
        mem_mb=24000,
        cpus_per_task=1,
        runtime=lambda wc, input: max(200,90*((os.path.getsize(input.aln)/1e6)/100)),
    log:
        "results/logs/hite_parserm_script_landscape/{species}.log"
    output:
        rclass = "results/hite/{species}/repeatmasker-reformat/{species}.landscape.Div.Rclass.tsv",
        rfam = "results/hite/{species}/repeatmasker-reformat/{species}.landscape.Div.Rfam.tsv",
        rname = "results/hite/{species}/repeatmasker-reformat/{species}.landscape.Div.Rname.tsv",
        cons = temp("results/hite/{species}/repeatmasker-reformat/tmp2_{species}.cons.fa"),
    shell:
        """
        LOGPATH=$(realpath {log})
        cp {input.cons} {output.cons}
        cd $(dirname {output.rclass})
        {params.script} -i $(basename {input.aln}) -l 50,1 -r $(basename {output.cons}) &> $LOGPATH
        cp $(basename {input.aln}).landscape.Div.Rclass.tab $(basename {output.rclass})
        cp $(basename {input.aln}).landscape.Div.Rfam.tab $(basename {output.rfam})
        cp $(basename {input.aln}).landscape.Div.Rname.tab $(basename {output.rname})
        """