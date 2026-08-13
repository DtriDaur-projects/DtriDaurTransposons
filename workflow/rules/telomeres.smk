rule get_jaes_htt_orf1_aa_seqs:
    output:
        "results/telomeres/jaes_seqs/jaes_htt_orf1_aa.fasta"
    singularity:
        config.get("SEQKIT_CONTAINER")
    resources:
        mem_mb = 8000,
        runtime = 10,
        cpus_per_task = 1
    shell:
        """
        wget -qO - https://raw.githubusercontent.com/jaehakson/DrosophilaTelomericRetrotransposons/refs/heads/main/telo_TEs_ORF1_AA.fasta | \
            seqkit grep -n -r -p "D.auraria|D.triauraria" > {output}
        """

rule get_jaes_htt_orf2_aa_seqs:
    output:
        "results/telomeres/jaes_seqs/jaes_htt_orf2_aa.fasta"
    singularity:
        config.get("SEQKIT_CONTAINER")
    resources:
        mem_mb = 8000,
        runtime = 10,
        cpus_per_task = 1
    shell:
        """
        wget -qO - https://raw.githubusercontent.com/jaehakson/DrosophilaTelomericRetrotransposons/refs/heads/main/telo_TEs_ORF2_AA.fasta | \
            seqkit grep -n -r -p "D.auraria|D.triauraria" > {output}
        """

rule get_jaes_htt_cons_nt_seqs:
    output:
        "results/telomeres/jaes_seqs/jaes_htt_cons_nt.fasta"
    singularity:
        config.get("SEQKIT_CONTAINER")
    resources:
        mem_mb = 8000,
        runtime = 10,
        cpus_per_task = 1
    shell:
        """
        wget -qO - https://raw.githubusercontent.com/jaehakson/DrosophilaTelomericRetrotransposons/refs/heads/main/telo_TEs_396families_dna.fasta | \
            seqkit grep -n -r -p "D.auraria|D.triauraria" > {output}
        """


rule miniprot_htt_orfs:
    input:
        orf1 = rules.get_jaes_htt_orf1_aa_seqs.output,
        orf2 = rules.get_jaes_htt_orf2_aa_seqs.output,
        g = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        paf = "results/telomeres/miniprot_htt_orfs/{species}.htt_orfs.paf"
    singularity:
        config.get("MINIPROT_CONTAINER")
    resources:
        mem_mb = 12000,
        runtime = 20,
        cpus_per_task = 8
    threads: 8
    log:
        "results/logs/telomeres/miniprot_htt_orfs/{species}.log"
    shell:
        """
        miniprot -N1000 -c500k --outn 1000 --outs 0.2 -t{threads} {input.g} <(cat {input.orf1} {input.orf2}) > {output.paf} 2> {log}
        """

rule minimap2_htt_cons:
    input:
        cons = rules.get_jaes_htt_cons_nt_seqs.output,
        g = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        paf = "results/telomeres/minimap2_htt_cons/{species}.htt_cons.paf"
    singularity:
        config.get("MINIMAP2_CONTAINER")
    resources:
        mem_mb = 12000,
        runtime = 20,
        cpus_per_task = 8
    threads: 8
    log:
        "results/logs/telomeres/minimap2_htt_cons/{species}.log"
    shell:
        """
        minimap2 -t{threads} -c -N1000000 -f1000 -r100,100 {input.g} {input.cons} > {output.paf} 2> {log}
        """

rule repeatmasker_jaes_htt:
    input:
        repeats = rules.get_jaes_htt_cons_nt_seqs.output,
        g = lambda wc: config.get("ASSEMBLIES").get(wc.species),
    output:
        g = temp("results/telomeres/repeatmasker/{species}_genome.fasta"),
        unmasked = 'results/telomeres/repeatmasker/{species}_genome.fasta.cat.gz',
        masked = 'results/telomeres/repeatmasker/{species}_genome.fasta.masked',
        out = 'results/telomeres/repeatmasker/{species}_genome.fasta.out',
        gff = 'results/telomeres/repeatmasker/{species}_genome.fasta.out.gff',
        tbl ='results/telomeres/repeatmasker/{species}_genome.fasta.tbl',
    threads:
        48
    params:
        dir = "results/telomeres/repeatmasker/",
    #conda:
    #    "../envs/earlgrey_numpy_bio.yaml"
    singularity:
        config.get("REPEATMASKER_CONTAINER")
    resources:
        mem_mb=128000,
        cpus=48,
        runtime=360,
    shadow: "minimal"
    shell:
        """
        cp {input.g} {output.g}
        pixi run -e repeatmask RepeatMasker -pa {threads} \
            -lib {input.repeats} -gff \
            -dir {params.dir} \
            {output.g}
        """

rule only_htt_from_rpm:
    input:
        rules.repeatmasker_jaes_htt.output.gff,
    output:
        gff = "results/telomeres/repeatmasker/{species}_genome.fasta.out.htt.gff"
    shell:
        """
        grep -v ')n' {input} > {output}
        """

