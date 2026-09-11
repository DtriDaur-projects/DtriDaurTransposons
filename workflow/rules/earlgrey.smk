# ------------------------------------------------------------------------------
# De novo repeat finding
# ------------------------------------------------------------------------------

rule earlgrey_setup:
    """
    This rule is a dummy rule to ensure that the earlgrey rule is run once first to configure the DFAM libraries appropriately.
    If not, running two rules at once will create something race-like and one rule will fail.
    """
    output:
        "configure_dfam40.sh"
    threads:
        1
    resources:
        runtime=12,
        mem_mb=12000,
        cpus_per_task=1,
    log:
        err = "results/logs/earlgrey/setup.err",
        out = "results/logs/earlgrey/setup.out"
    shell:
        """
        pixi run -e repeatmask earlGrey 2> {log.err} > {log.out} || true
        """

rule earlgrey_dummy:
    """
    This rule is a dummy rule to ensure that the earlgrey rule is run once first to configure the DFAM libraries appropriately.
    If not, running two rules at once will create something race-like and one or both actual earlgrey runs will fail.
    """
    input:
        g = config.get("DUMMY_ASM")
    output:
        touch("results/earlgrey/dummy.done"),
        directory(multiext("results/earlgrey/dummy_EarlGrey/dummy_","summaryFiles")),
        "results/earlgrey/dummy_EarlGrey/dummyEarlGrey.log",
    threads:
        8
    shadow: "minimal"
    resources:
        runtime=60,
        mem_mb=48000,
        cpus_per_task=8,
    log:
        err = "results/logs/earlgrey/dummy.err",
        out = "results/logs/earlgrey/dummy.out"
    shell:
        """
        cp {input.g} dummy.fasta &&
        pixi run -e repeatmask earlGrey -g dummy.fasta -s dummy -c yes -m yes -d yes -e yes -q yes -o results/earlgrey/ -t {threads} -r 7215 > {log.out} 2> {log.err} 
        touch {output}
        """

checkpoint earlgrey:
    """
    note that this takes the non-renamed assembly, so we can rename the sequences with the species name later

    options:


    """
    input:
        rules.earlgrey_dummy.output[0],
        g = lambda wc: config.get("ASSEMBLIES").get(wc.species)
    output:
        dne = touch("results/earlgrey/{species}.done"),
        odir = directory("results/earlgrey/{species}_EarlGrey/{species}_summaryFiles")
    params:
        opat = "results/earlgrey/{species}_EarlGrey/{species}_"
        #directory(multiext("results/earlgrey/{species}_EarlGrey/{species}_","Database","summaryFiles","RepeatLandscape")),
        #"results/earlgrey/{species}_EarlGrey/{species}_EarlGrey.log",
    #shadow: "minimal"
    #log:
        #err = "results/logs/earlgrey/{species}.err",
        #out = "results/logs/earlgrey/{species}.out"
    resources:
        runtime=60*48,
        mem_mb=256000,
        cpus_per_task=18,
    threads: 18
    shell:
        """
        cp {input.g} $(basename {input.g})
        pixi run -e repeatmask earlGrey -g $(basename {input.g}) -s {wildcards.species} -o results/earlgrey/ -t {threads} -m yes -d yes -q yes
        """


# ------------------------------------------------------------------------------
# renaming with species name to make life easier later, also removing rRNA and tRNA
# bc we have a separate pipeline for that
# ------------------------------------------------------------------------------

localrules: get_renamed_softmasked_genome
rule get_renamed_softmasked_genome:
    """
    #1# is the haplotype number per panSN spec, but we're only using one haplotype per species
    had to feed non panSN assembly to earlgrey, so we rename the sequences with the species name here
    """
    input:
        g= rules.earlgrey.params.opat+"summaryFiles/{species}.softmasked.fasta",
    output:
        g = "results/earlgrey-renamed/{species}.genome.softmasked.panSN.fasta",
        g1 = "results/earlgrey-renamed/{species}.genome.softmasked.fasta",
    params:
        g = lambda wildcards,input: input.g + "/{x}.softmasked.fasta".format(x=wildcards.species),
    shell:
        """
        cp {input.g} {output.g1}
        if file {input.g} | grep -q 'gzip compressed data'; then
            gunzip -c {input.g} | seqkit replace -p '^' -r "{wildcards.species}#1#" > {output.g}
        else
            seqkit replace -p '^' -r "{wildcards.species}#1#" {input.g} > {output.g}
        fi
        """

rule rename_split_combine_earlgrey_libraries:
    """
    want to track which species the library came from, so we rename the sequences with the species name, but not for known tes.
    We also create versions without rRNA and tRNA sequences because they aren't really TEs and we have tRNAscan and barrnap for this.
    """
    input:
        daur = rules.earlgrey.output.odir.format(species="daur") + "/daur-families.fa.strained",
        dtri = rules.earlgrey.output.odir.format(species="dtri") + "/dtri-families.fa.strained",
        #daur = rules.earlgrey.params.opat.format(species="daur") + "summaryFiles/daur-families.fa.strained",
        #dtri = rules.earlgrey.params.opat.format(species="dtri") + "summaryFiles/dtri-families.fa.strained",
        #daur = rules.earlgrey.params.opat.format(species="daur") +"summaryFiles/daur.softmasked.fasta",
        #dtri = rules.earlgrey.params.opat.format(species="dtri") +"summaryFiles/dtri.softmasked.fasta",
    output:
        denovo = "results/earlgrey-renamed/earlgrey_denovo.fasta",
        daur_denovo = "results/earlgrey-renamed/daur_denovo.fasta",
        dtri_denovo = "results/earlgrey-renamed/dtri_denovo.fasta",

        denovo_no_rrna_trna = "results/earlgrey-renamed/earlgrey_denovo.no_rrna_trna.fasta",
        daur_denovo_no_rrna_trna = "results/earlgrey-renamed/daur_denovo.no_rrna_trna.fasta",
        dtri_denovo_no_rrna_trna = "results/earlgrey-renamed/dtri_denovo.no_rrna_trna.fasta",

        denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/earlgrey_denovo.no_rrna_trna_no_satellite.fasta",
        daur_denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/daur_denovo.no_rrna_trna_no_satellite.fasta",
        dtri_denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/dtri_denovo.no_rrna_trna_no_satellite.fasta",

        denovo_satellite = "results/earlgrey-renamed/earlgrey_denovo.satellite.fasta",
        daur_denovo_satellite = "results/earlgrey-renamed/daur_denovo.satellite.fasta",
        dtri_denovo_satellite = "results/earlgrey-renamed/dtri_denovo.satellite.fasta",
    #params:
    #    daur_denovo = lambda wildcards,input: input.daur + "/daur-families.fa",
    #    dtri_denovo = lambda wildcards,input: input.dtri + "/dtri-families.fa",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    script:
        "../scripts/transposons/rename_split_combine_earlgrey_libraries_v2.R"


# ------------------------------------------------------------------------------
# clustering and making a lookup table for transposons
# ------------------------------------------------------------------------------

rule cdhit_cluster_tes:
    """
    Rationale for 80% identity and 90% identity as reasonable cutoffs. https://genomebiology.biomedcentral.com/articles/10.1186/s13059-018-1479-0
    
    previously used
    -g 1 -aS 0.8 -c 0.8 -n 5 -d 150
    now using
    -d 0 -aS 0.8 -c 0.8 -G 0  -g 1 -b 500 -r 1 to match earlgrey methods, if we were to use their clustering
    The point of this is to get possible non-autonomous and chimeric tes annotated separately,
    but still retain the ability to find TEs that are similar within and between species
    """

    input:
        fa = rules.rename_split_combine_earlgrey_libraries.output.denovo_no_rrna_trna,
    output:
        clusters = 'results/earlgrey-renamed/cdhit.xspp.fasta.clstr',
        fasta = 'results/earlgrey-renamed/cdhit.xspp.fasta',
        parsed = 'results/earlgrey-renamed/cdhit.xspp.fasta.clstr.tsv'
    resources:
        runtime=248,
        mem_mb=48000,
        cpus_per_task=48,
    params:
        args= "-d 0 -aS 0.8 -c 0.8 -G 0  -g 1 -b 500 -r 1"
    shell:
        """
        cd-hit-est -i {input.fa} -T {resources.cpus_per_task} -M {resources.mem_mb} {params.args} -o {output.fasta} &&
        clstr2txt.pl {output.clusters} > {output.parsed}
        """


# ------------------------------------------------------------------------------
# get renamed and reformatted te gtfs
# ------------------------------------------------------------------------------

rule make_transposon_lookup_and_anno:
    """
    make a lookup table for the transposons and also make gtf files for the transposons
    this also renamed the chr names to fit panSN bc earlgrey doesn't liket he chr names
    but downstream we want the panSN names
    """
    input:
        tsv = rules.cdhit_cluster_tes.output.parsed,
        daur = rules.earlgrey.params.opat.format(species="daur") + "summaryFiles/daur.filteredRepeats.gff",
        dtri = rules.earlgrey.params.opat.format(species="dtri") + "summaryFiles/dtri.filteredRepeats.gff",
        te_fa = rules.rename_split_combine_earlgrey_libraries.output.denovo,
    output:
        tsv="results/earlgrey-renamed/transposon_lookup.tsv.gz",
        classes = "results/earlgrey-renamed/transposon_classes.tsv.gz",
        daur_earlgrey_gff3 = "results/earlgrey-renamed/daur.earlgrey.gff3",
        dtri_earlgrey_gff3 = "results/earlgrey-renamed/dtri.earlgrey.gff3",
        daur_gtf = "results/earlgrey-renamed/daur.repeats.gtf",
        dtri_gtf = "results/earlgrey-renamed/dtri.repeats.gtf",
        daur_bed = "results/earlgrey-renamed/daur.repeats.bed",
        dtri_bed = "results/earlgrey-renamed/dtri.repeats.bed",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    script:
        "../scripts/transposons/make_transposon_lookup_v3.R"

# rule get_per_insertion_sequences:
#     """
#     get the sequences of the individual insertions, accounting for strand
#     """
#     input:
#         g= lambda wc: config.get("ASSEMBLIES").get(wc.species),
#         bed = "results/earlgrey-renamed/{species}.repeats.bed",
#     output:
#         fa = "results/earlgrey-renamed/{species}.repeat_copies.fasta",
#     resources:
#         runtime=10,
#         mem_mb=8000,
#         cpus_per_task=1,
#     singularity:
#         config.get("BEDTOOLS_CONTAINER")
#     shell:
#         """
#         bedtools getfasta -fo {output.fa} -nameOnly -s -fi {input.g} -bed {input.bed}
#         """

# rule per_family_te_density:
#     input:
#         fai = lambda wc: config.get("ASSEMBLIES").get(wc.species) + ".fai",
#         tes = "results/earlgrey-renamed/{species}.earlgrey.gtf",
#     output:
#         odir = directory("results/earlgrey-renamed/per_family_te_density/{species}/"),
#         tsv = "results/earlgrey-renamed/per_family_te_density/{species}_per_family_te_density.tsv.gz",
#     conda:
#         "../envs/egdb.yaml"
#     resources:
#         runtime=30,
#         mem_mb=18000,
#         cpus_per_task=1,
#     script:
#         "../scripts/transposons/per_family_te_density.R"

# checkpoint get_consensus_sequences:
#     input:
#         fa = rules.rename_split_combine_earlgrey_libraries.output.combined_no_rrna_trna,
#     output:
#         odir = directory("results/transposons/consensus_sequences/"),
#     singularity:
#         config.get("SEQKIT_CONTAINER")
#     resources:
#         runtime=10,
#         mem_mb=8000,
#         cpus_per_task=1,
#     shell:
#         """
#         seqkit split -i --id-regexp "^([^#]+)" {input.fa} -O {output.odir} --by-id-prefix ""
#         """

rule annotate_cons_seqs_with_orfs:
    input:
        fa = rules.rename_split_combine_earlgrey_libraries.output.denovo_no_rrna_trna,
    output:
        tmpfasta = temp("results/transposonPSI/{species}/{species}.consensus.fasta"),
        allhits = "results/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits",
        chains = "results/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains",
        bestchains = "results/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.bestPerLocus",
        gff3 = "results/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.gff3",
        bestgff3 = "results/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.bestPerLocus.gff3",
        log = "results/transposonPSI/{species}/formatdb.log",
        log2 = "results/transposonPSI/{species}/transposonPSI.log",
    resources:
        runtime=240,
        mem_mb=12000,
        cpus_per_task=1,
    shell:
        """
        cp {input.fa} {output.tmpfasta} &&
        cd $(dirname {output.tmpfasta}) &&
        transposonPSI.pl $(basename {output.tmpfasta}) nuc &> $(basename {output.log2})
        """







