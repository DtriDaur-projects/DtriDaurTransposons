
# ------------------------------------------------------------------------------
# we know via silva 2023 that there is a link from dmgsat1 to helitrons,
# so scan genome again with a helitron specific tool
# --------------------------------------------------------------------------------

rule heliano:
    """
    see https://github.com/Zhenlisme/heliano/wiki/3.-Deep-usage-of-HELIANO
    for param suggestions used here, with tweaks as appropriate
    -dn 6000 -sim_tir 90 --nearest -is1 0 -is2 0

    also attempting default params

    note that multithreading may cause issues during a sort step, where heliano expects a sort
    version that has multithreading, but the sort in the heliano container does not

    So best to run this via conda

    also, it doesn't like non-alphabetic characters in the fasta header, so i either use the centromere seqs
    i used for hicat (which has a similar bug) or use the non PanSN-spec named fasta
    """
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species)
    output:
        tfa = temp("results/heliano/tmp.{species}.fa"),
        tfai = temp("results/heliano/tmp.{species}.fa.fai"),
        boundary = "results/heliano/{species}/Boundary.tbl",
        hle1 = temp(directory("results/heliano/{species}/HLE1")),
        hle2 = temp(directory("results/heliano/{species}/HLE2")),
        pairlist = "results/heliano/{species}/pairlist.tbl",
        bed = "results/heliano/{species}/RC.representative.bed",
        fa = "results/heliano/{species}/RC.representative.fa",
        TIR = "results/heliano/{species}/TIR_count.tbl",
    params:
        odir = directory("results/heliano/{species}"),
    #singularity:
    #    config.get("HELIANO_CONTAINER"),
    conda:
        "../envs/heliano.yaml",
    resources:
        runtime=720,
        mem_mb=96000,
        cpus_per_task=24,
    threads: 
        24
    log:
        "results/logs/heliano/{species}.log",
    shell:
        """
        cp {input.fa} {output.tfa}
        samtools faidx {output.tfa}
        rmdir results/heliano/{wildcards.species}/
        heliano -g {output.tfa} -n {threads} -o {params.odir} -n {threads} -is1 1 -is2 1 -p 1e-5 -s 30 -pt 1 -sim_tir 100 &> {log}
        """