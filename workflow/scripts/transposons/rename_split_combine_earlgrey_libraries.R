library(Biostrings)

aur <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                           snakemake@params$daur_denovo,
                                           "results/transposons/earlgrey/daur_EarlGrey/daur_summaryFiles/daur-families.fa.strained.clstrd.fa"))

tri <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                           snakemake@params$dtri_denovo,
                                           "results/transposons/earlgrey/dtri_EarlGrey/dtri_summaryFiles/dtri-families.fa.strained.clstrd.fa"))

aur_comb <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                                snakemake@params$daur_combined,
                                                "results/transposons/earlgrey/daur_EarlGrey/daur_summaryFiles/daur_combined_library.fasta"))
tri_comb <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                                snakemake@params$dtri_combined,
                                                "results/transposons/earlgrey/dtri_EarlGrey/dtri_summaryFiles/dtri_combined_library.fasta"))

stopifnot(all(names(aur_comb[!aur_comb %in% aur]) == names(tri_comb[!tri_comb %in% tri])))
known_nms <- unique(c(names(aur_comb[!aur_comb %in% aur]),names(tri_comb[!tri_comb %in% tri])))

known <- aur_comb[known_nms]

names(aur) <- paste0("daur_", names(aur))
names(tri) <- paste0("dtri_", names(tri))

combined <- c(aur,tri,known)
denovo <- c(aur,tri)

#anon func to get seqs prned of tRNA or rRNA. Leave SINEs in!
remove_rrna_trna <-  \(x) x[names(x)[!grepl("rRNA|#tRNA",names(x))]]
get_rrna_trna <-  \(x) x[names(x)[grepl("rRNA|#tRNA",names(x))]]
remove_satellites <-  \(x) x[names(x)[!grepl("Satellite",names(x))]]
get_satellites <-  \(x) x[names(x)[grepl("Satellite",names(x))]]

# export denovo, known, and combined libraries
writeXStringSet(denovo,snakemake@output$denovo)
writeXStringSet(known,snakemake@output$known)
writeXStringSet(combined,snakemake@output$combined)
writeXStringSet(aur,snakemake@output$daur_denovo)
writeXStringSet(tri,snakemake@output$dtri_denovo)
writeXStringSet(c(aur,known),snakemake@output$daur_combined)
writeXStringSet(c(tri,known),snakemake@output$dtri_combined)

writeXStringSet(denovo |> remove_rrna_trna(), snakemake@output$denovo_no_rrna_trna)
writeXStringSet(known |> remove_rrna_trna(),snakemake@output$known_no_rrna_trna)
writeXStringSet(combined |> remove_rrna_trna(),snakemake@output$combined_no_rrna_trna)
writeXStringSet(aur |> remove_rrna_trna(),snakemake@output$daur_denovo_no_rrna_trna)
writeXStringSet(tri |> remove_rrna_trna(),snakemake@output$dtri_denovo_no_rrna_trna)
writeXStringSet(c(aur,known) |> remove_rrna_trna(),snakemake@output$daur_combined_no_rrna_trna)
writeXStringSet(c(tri,known) |> remove_rrna_trna(),snakemake@output$dtri_combined_no_rrna_trna)


writeXStringSet(denovo |> remove_rrna_trna() |> remove_satellites(), snakemake@output$denovo_no_rrna_trna_no_satellite)
writeXStringSet(known |> remove_rrna_trna() |> remove_satellites(),snakemake@output$known_no_rrna_trna_no_satellite)
writeXStringSet(combined |> remove_rrna_trna() |> remove_satellites(),snakemake@output$combined_no_rrna_trna_no_satellite)
writeXStringSet(aur |> remove_rrna_trna() |> remove_satellites(),snakemake@output$daur_denovo_no_rrna_trna_no_satellite)
writeXStringSet(tri |> remove_rrna_trna() |> remove_satellites(),snakemake@output$dtri_denovo_no_rrna_trna_no_satellite)
writeXStringSet(c(aur,known) |> remove_rrna_trna() |> remove_satellites(),snakemake@output$daur_combined_no_rrna_trna_no_satellite)
writeXStringSet(c(tri,known) |> remove_rrna_trna() |> remove_satellites(),snakemake@output$dtri_combined_no_rrna_trna_no_satellite)

writeXStringSet(denovo |> get_satellites(), snakemake@output$denovo_satellite)
writeXStringSet(known |> get_satellites(),snakemake@output$known_satellite)
writeXStringSet(combined |> get_satellites(),snakemake@output$combined_satellite)
writeXStringSet(aur |> get_satellites(),snakemake@output$daur_denovo_satellite)
writeXStringSet(tri |> get_satellites(),snakemake@output$dtri_denovo_satellite)
writeXStringSet(c(aur,known) |> get_satellites(),snakemake@output$daur_combined_satellite)
writeXStringSet(c(tri,known) |> get_satellites(),snakemake@output$dtri_combined_satellite)