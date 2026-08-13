rule transposonpsi_genome:
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species)
    output:
        tmpfasta = temp("results/transposonPSI-genome/{species}/{species}.genome.fasta"),
        #tmpfai = temp("results/transposonPSI-genome/{species}/{species}.genome.fasta.fai"),
        allhits = "results/transposonPSI-genome/{species}/{species}.genome.fasta.TPSI.allHits",
        chains = "results/transposonPSI-genome/{species}/{species}.genome.fasta.TPSI.allHits.chains",
        bestchains = "results/transposonPSI-genome/{species}/{species}.genome.fasta.TPSI.allHits.chains.bestPerLocus",
        gff3 = "results/transposonPSI-genome/{species}/{species}.genome.fasta.TPSI.allHits.chains.gff3",
        bestgff3 = "results/transposonPSI-genome/{species}/{species}.genome.fasta.TPSI.allHits.chains.bestPerLocus.gff3",
        log = "results/transposonPSI-genome/{species}/formatdb.log",
        log2 = "results/transposonPSI-genome/{species}/transposonPSI.log",
    #singularity:
    #    config.get("TRANSPOSONPSI_CONTAINER")
    resources:
        runtime=120,
        mem_mb=12000,
        cpus_per_task=1,
    shell:
        """
        cp {input.fa} {output.tmpfasta} &&
        cd $(dirname {output.tmpfasta}) &&
        transposonPSI.pl $(basename {output.tmpfasta}) nuc &> $(basename {output.log2})
        """