# ----------------------------------------------------------------------------
# collect transposon results
# ----------------------------------------------------------------------------
rule step1:
    input:
        expand(rules.earlgrey.output,species=SP),

rule collect_earlgrey_results:
    input:
        expand(rules.earlgrey.output,species=SP),
        "results/earlgrey-renamed/earlgrey_denovo.no_rrna_trna.fasta",
        expand(rules.get_renamed_softmasked_genome.output,species=SP),
        'results/earlgrey-renamed/cdhit.xspp.fasta.clstr.tsv',
        expand('results/earlgrey-renamed/transposon_lookup.tsv.gz',info=["lookup","classes"]),
        expand('results/earlgrey-renamed/{sp}.repeats.{fmt}',sp=SP,fmt=['bed','gtf']),
        #expand(rules.get_per_insertion_sequences.output,species=SP),
        #expand(rules.per_family_te_density.output.tsv,species=SP),
        #rules.get_consensus_sequences.output.odir,
        expand(rules.annotate_cons_seqs_with_orfs.output.bestgff3, species=SP),
        
        
# rule collect_heliano_results:
#     input:        
#         expand(rules.heliano.output.bed,species=SP),
        
        
# rule collect_hite_results:
#     input:
#         expand(rules.hite.output.all_cons,species=SP),
#         expand(rules.hite_parserm_script_landscape.output,species=SP),
#         expand(rules.hite_parserm_script_summary.output,species=SP),
#         expand(rules.hite_recalc_divergence.output,species=SP),
#         expand(rules.hite_rmout2fasta.output.fa,species=SP),
#         expand(rules.hite_repeatmasker.output.gff,species=SP),

rule collect_transposonpsi_results:
    input:
        expand(rules.transposonpsi_genome.output.bestgff3, species=SP),

rule collect_telomere_results:
    input:
        expand(rules.miniprot_htt_orfs.output.paf,species=SP),
        expand(rules.minimap2_htt_cons.output.paf,species=SP),
        expand(rules.repeatmasker_jaes_htt.output.gff,species=SP),
        expand(rules.only_htt_from_rpm.output.gff,species=SP),


rule bundle:
    input:
        rules.collect_telomere_results.input,
        rules.collect_transposonpsi_results.input,
        #rules.collect_hite_results.input,
        #rules.collect_heliano_results.input,
        rules.collect_earlgrey_results.input,