# ------------------------------------------------------------------------------
# De novo repeat finding
# ------------------------------------------------------------------------------

rule earlgrey_dummy:
    """
    This rule is a dummy rule to ensure that the earlgrey rule is run once first to configure the DFAM libraries appropriately.
    If not, running two rules at once will create something race-like and one rule will fail.
    """
    input:
        g = config.get("DUMMY_ASM")
    output:
        touch("results/earlgrey/dummy.done"),
        directory(multiext("results/earlgrey/dummy_EarlGrey/dummy_","summaryFiles","RepeatMasker_Against_Custom_Library","RepeatLandscape")),
        "results/earlgrey/dummy_EarlGrey/dummyEarlGrey.log",
    conda:
        "../envs/earlgrey_numpy_bio.yaml"
    threads:
        24
    shadow: "minimal"
    resources:
        runtime=60,
        mem_mb=12000,
        cpus_per_task=24,
    log:
        err = "results/logs/earlgrey/dummy.err",
        out = "results/logs/earlgrey/dummy.out"
    shell:
        """
        awk '/^>/ {{if (seq++ == 2) exit}} {{print}}' {input.g} > dummy.fasta &&
        earlGrey -g dummy.fasta -s dummy -o results/earlgrey/ -t {threads} -r 7215 > {log.out} 2> {log.err} 
        touch {output}
        """

rule earlgrey:
    """
    note that this takes the non-renamed assembly, so we can rename the sequences with the species name later
    """
    input:
        rules.earlgrey_dummy.output[0],
        g = lambda wc: config.get("ASSEMBLIES").get(wc.species)
    output:
        directory(multiext("results/earlgrey/{species}_EarlGrey/{species}_","summaryFiles","RepeatMasker_Against_Custom_Library","RepeatLandscape")),
        "results/earlgrey/{species}_EarlGrey/{species}EarlGrey.log",
    conda:
        "../envs/earlgrey_numpy_bio.yaml"
    shadow: "minimal"
    log:
        err = "results/logs/earlgrey/{species}.err",
        out = "results/logs/earlgrey/{species}.out"
    resources:
        runtime=60*24,
        mem_mb=256000,
        cpus_per_task=64,
    threads: 64
    shell:
        """
        earlGrey -g {input.g} -s {wildcards.species} -o results/earlgrey/ \
            -t {threads} -r 7215 \
            -c yes -m yes -d yes > {log.out} 2> {log.err} 
        """


# ------------------------------------------------------------------------------
# renaming with species name to make life easier later, also removing rRNA and tRNA
# bc we have a separate pipeline for that
# ------------------------------------------------------------------------------

rule get_renamed_softmasked_genome:
    """
    #1# is the haplotype number per panSN spec, but we're only using one haplotype per species
    had to feed non panSN assembly to earlgrey, so we rename the sequences with the species name here
    """
    input:
        g= rules.earlgrey.output[0],
    output:
        g = "results/earlgrey-renamed/{species}.genome.softmasked.panSN.fasta",
        g1 = "results/earlgrey-renamed/{species}.genome.softmasked.fasta",
    singularity:
        config.get("SEQKIT_CONTAINER")
    params:
        g = lambda wildcards,input: input.g + "/{x}.softmasked.fasta".format(x=wildcards.species),
    shell:
        """
        cp {params.g} {output.g1}
        if file {params.g} | grep -q 'gzip compressed data'; then
            gunzip -c {params.g} | seqkit replace -p '^' -r "{wildcards.species}#1#" > {output.g}
        else
            seqkit replace -p '^' -r "{wildcards.species}#1#" {params.g} > {output.g}
        fi
        """

rule rename_split_combine_earlgrey_libraries:
    """
    want to track which species the library came from, so we rename the sequences with the species name, but not for known tes.
    We also create versions without rRNA and tRNA sequences because they aren't really TEs and we have tRNAscan and barrnap for this.
    """
    input:
        daur = "results/earlgrey/daur_EarlGrey/daur_summaryFiles/",
        dtri = "results/earlgrey/dtri_EarlGrey/dtri_summaryFiles/",
    output:
        denovo = "results/earlgrey-renamed/earlgrey_denovo.fasta",
        known = "results/earlgrey-renamed/known.fasta",
        combined = "results/earlgrey-renamed/combined.fasta",
        daur_denovo = "results/earlgrey-renamed/daur_denovo.fasta",
        dtri_denovo = "results/earlgrey-renamed/dtri_denovo.fasta",
        daur_combined = "results/earlgrey-renamed/daur_combined.fasta",
        dtri_combined = "results/earlgrey-renamed/dtri_combined.fasta",

        denovo_no_rrna_trna = "results/earlgrey-renamed/earlgrey_denovo.no_rrna_trna.fasta",
        known_no_rrna_trna = "results/earlgrey-renamed/known.no_rrna_trna.fasta",
        combined_no_rrna_trna = "results/earlgrey-renamed/combined.no_rrna_trna.fasta",
        daur_denovo_no_rrna_trna = "results/earlgrey-renamed/daur_denovo.no_rrna_trna.fasta",
        dtri_denovo_no_rrna_trna = "results/earlgrey-renamed/dtri_denovo.no_rrna_trna.fasta",
        daur_combined_no_rrna_trna = "results/earlgrey-renamed/daur_combined.no_rrna_trna.fasta",
        dtri_combined_no_rrna_trna = "results/earlgrey-renamed/dtri_combined.no_rrna_trna.fasta",

        denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/earlgrey_denovo.no_rrna_trna_no_satellite.fasta",
        known_no_rrna_trna_no_satellite = "results/earlgrey-renamed/known.no_rrna_trna_no_satellite.fasta",
        combined_no_rrna_trna_no_satellite = "results/earlgrey-renamed/combined.no_rrna_trna_no_satellite.fasta",
        daur_denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/daur_denovo.no_rrna_trna_no_satellite.fasta",
        dtri_denovo_no_rrna_trna_no_satellite = "results/earlgrey-renamed/dtri_denovo.no_rrna_trna_no_satellite.fasta",
        daur_combined_no_rrna_trna_no_satellite = "results/earlgrey-renamed/daur_combined.no_rrna_trna_no_satellite.fasta",
        dtri_combined_no_rrna_trna_no_satellite = "results/earlgrey-renamed/dtri_combined.no_rrna_trna_no_satellite.fasta",

        denovo_satellite = "results/earlgrey-renamed/earlgrey_denovo.satellite.fasta",
        known_satellite = "results/earlgrey-renamed/known.satellite.fasta",
        combined_satellite = "results/earlgrey-renamed/combined.satellite.fasta",
        daur_denovo_satellite = "results/earlgrey-renamed/daur_denovo.satellite.fasta",
        dtri_denovo_satellite = "results/earlgrey-renamed/dtri_denovo.satellite.fasta",
        daur_combined_satellite = "results/earlgrey-renamed/daur_combined.satellite.fasta",
        dtri_combined_satellite = "results/earlgrey-renamed/dtri_combined.satellite.fasta",
    params:
        daur_denovo = lambda wildcards,input: input.daur + "/daur-families.fa.strained.clstrd.fa",
        dtri_denovo = lambda wildcards,input: input.dtri + "/dtri-families.fa.strained.clstrd.fa",
        daur_combined = lambda wildcards,input: input.daur + "/daur_combined_library.fasta",
        dtri_combined = lambda wildcards,input: input.dtri + "/dtri_combined_library.fasta",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    singularity:
        config.get("BIOSTRINGS_CONTAINER")
    script:
        "../scripts/transposons/rename_split_combine_earlgrey_libraries.R"


# ------------------------------------------------------------------------------
# clustering and making a lookup table for transposons
# ------------------------------------------------------------------------------

rule cdhit_cluster_tes:
    """
    Rationale for 80% identity and 90% identity as reasonable cutoffs. https://genomebiology.biomedcentral.com/articles/10.1186/s13059-018-1479-0
    """
    input:
        fa = rules.rename_split_combine_earlgrey_libraries.output.combined_no_rrna_trna,
    output:
        clusters = 'results/earlgrey-renamed/cdhit.xspp.fasta.clstr',
        fasta = 'results/earlgrey-renamed/cdhit.xspp.fasta',
        parsed = 'results/earlgrey-renamed/cdhit.xspp.fasta.clstr.tsv'
    #singularity:
    #    config.get("CDHIT_CONTAINER")
    conda:
        "../envs/cdhit.yaml"
    resources:
        runtime=20,
        mem_mb=24000,
        cpus_per_task=24,
    shell:
        """
        cd-hit-est -r 1 -i {input.fa} -T {resources.cpus_per_task} -M {resources.mem_mb} -g 1 -aS 0.8 -c 0.8 -n 5 -d 150 -o {output.fasta} &&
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
        daur = "results/earlgrey/daur_EarlGrey/daur_summaryFiles/",
        dtri = "results/earlgrey/dtri_EarlGrey/dtri_summaryFiles/",
        te_fa = rules.rename_split_combine_earlgrey_libraries.output.combined,
    output:
        tsv="results/earlgrey-renamed/transposon_lookup.tsv.gz",
        classes = "results/earlgrey-renamed/transposon_classes.tsv.gz",
        daur_earlgrey_gtf = "results/earlgrey-renamed/daur.earlgrey.gtf",
        dtri_earlgrey_gtf = "results/earlgrey-renamed/dtri.earlgrey.gtf",
        daur_gtf = "results/earlgrey-renamed/daur.repeats.gtf",
        dtri_gtf = "results/earlgrey-renamed/dtri.repeats.gtf",
        daur_bed = "results/earlgrey-renamed/daur.repeats.bed",
        dtri_bed = "results/earlgrey-renamed/dtri.repeats.bed",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    params:
        daur = lambda wildcards,input: input.daur + "/daur.filteredRepeats.gff",
        dtri = lambda wildcards,input: input.dtri + "/dtri.filteredRepeats.gff",
    conda:
        "../envs/egdb.yaml"
    script:
        "../scripts/transposons/make_transposon_lookup.R"

rule get_per_insertion_sequences:
    """
    get the sequences of the individual insertions, accounting for strand
    """
    input:
        g= lambda wc: config.get("ASSEMBLIES").get(wc.species),
        bed = "results/earlgrey-renamed/{species}.repeats.bed",
    output:
        fa = "results/earlgrey-renamed/{species}.repeat_copies.fasta",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    singularity:
        config.get("BEDTOOLS_CONTAINER")
    shell:
        """
        bedtools getfasta -fo {output.fa} -nameOnly -s -fi {input.g} -bed {input.bed}
        """

rule per_family_te_density:
    input:
        fai = lambda wc: config.get("ASSEMBLIES").get(wc.species) + ".fai",
        tes = "results/earlgrey-renamed/{species}.earlgrey.gtf",
    output:
        odir = directory("results/earlgrey-renamed/per_family_te_density/{species}/"),
        tsv = "results/earlgrey-renamed/per_family_te_density/{species}_per_family_te_density.tsv.gz",
    conda:
        "../envs/egdb.yaml"
    resources:
        runtime=30,
        mem_mb=18000,
        cpus_per_task=1,
    script:
        "../scripts/transposons/per_family_te_density.R"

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
# ruleorder: annotate_cons_seqs_with_orfs > fasta_index
# rule annotate_cons_seqs_with_orfs:
#     input:
#         fa = rules.rename_split_combine_earlgrey_libraries.output.combined_no_rrna_trna,
#     output:
#         tmpfasta = temp("results/transposons/transposonPSI/{species}/{species}.consensus.fasta"),
#         #tmpfai = temp("results/transposons/transposonPSI/{species}/{species}.consensus.fasta.fai"),
#         allhits = "results/transposons/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits",
#         chains = "results/transposons/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains",
#         bestchains = "results/transposons/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.bestPerLocus",
#         gff3 = "results/transposons/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.gff3",
#         bestgff3 = "results/transposons/transposonPSI/{species}/{species}.consensus.fasta.TPSI.allHits.chains.bestPerLocus.gff3",
#         log = "results/transposons/transposonPSI/{species}/formatdb.log",
#         log2 = "results/transposons/transposonPSI/{species}/transposonPSI.log",
#     singularity:
#         config.get("TRANSPOSONPSI_CONTAINER")
#     resources:
#         runtime=120,
#         mem_mb=12000,
#         cpus_per_task=1,
#     shell:
#         """
#         cp {input.fa} {output.tmpfasta} &&
#         cd $(dirname {output.tmpfasta}) &&
#         transposonPSI.pl $(basename {output.tmpfasta}) nuc &> $(basename {output.log2})
#         """







