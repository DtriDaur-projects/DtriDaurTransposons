library(Biostrings)

aur <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                           snakemake@input$daur,
                                           "results/earlgrey/daur_EarlGrey/daur_summaryFiles/daur-families.fa.strained"))

tri <- Biostrings::readDNAStringSet(ifelse(exists("snakemake"),
                                           snakemake@input$dtri,
                                           "results/earlgrey/dtri_EarlGrey/dtri_summaryFiles/dtri-families.fa.strained"))

names(aur) <- paste0("daur_", names(aur))
names(tri) <- paste0("dtri_", names(tri))

denovo <- c(aur,tri)

#anon func to get seqs prned of tRNA or rRNA. Leave SINEs in!
remove_rrna_trna <-  \(x) x[names(x)[!grepl("rRNA|#tRNA",names(x))]]
get_rrna_trna <-  \(x) x[names(x)[grepl("rRNA|#tRNA",names(x))]]
remove_satellites <-  \(x) x[names(x)[!grepl("Satellite",names(x))]]
get_satellites <-  \(x) x[names(x)[grepl("Satellite",names(x))]]

# export denovo (combined + per species)
writeXStringSet(denovo,snakemake@output$denovo)
writeXStringSet(aur,snakemake@output$daur_denovo)
writeXStringSet(tri,snakemake@output$dtri_denovo)

writeXStringSet(denovo |> remove_rrna_trna(), snakemake@output$denovo_no_rrna_trna)
writeXStringSet(aur |> remove_rrna_trna(),snakemake@output$daur_denovo_no_rrna_trna)
writeXStringSet(tri |> remove_rrna_trna(),snakemake@output$dtri_denovo_no_rrna_trna)

writeXStringSet(denovo |> remove_rrna_trna() |> remove_satellites(), snakemake@output$denovo_no_rrna_trna_no_satellite)
writeXStringSet(aur |> remove_rrna_trna() |> remove_satellites(),snakemake@output$daur_denovo_no_rrna_trna_no_satellite)
writeXStringSet(tri |> remove_rrna_trna() |> remove_satellites(),snakemake@output$dtri_denovo_no_rrna_trna_no_satellite)

writeXStringSet(denovo |> get_satellites(), snakemake@output$denovo_satellite)
writeXStringSet(aur |> get_satellites(),snakemake@output$daur_denovo_satellite)
writeXStringSet(tri |> get_satellites(),snakemake@output$dtri_denovo_satellite)
