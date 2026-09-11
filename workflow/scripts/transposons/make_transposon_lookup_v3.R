library(tidyverse)
library(plyranges)
library(rtracklayer)


# ---------------------------------------------------------------------
# make "Orthogroup"-like names for the transposons based on cdhit clusters
# ---------------------------------------------------------------------

# take a character vector, 
# if length 1, return the same thing
# if length >1 and some known te is in there, return that name + "-like"
# if length >1 and dtri only in there, dtri_clstr_N, same idea for daur
# if length >1 and both species TEs are included, shared_clstr_N
tes <- read_tsv(ifelse(exists("snakemake"),snakemake@input$tsv,"results/earlgrey-renamed/cdhit.xspp.fasta.clstr.tsv"))

tes <- tes |> dplyr::select(id,clstr) |>
  separate(id,into=c("id","class"),sep="#") 

rename_te_clusters <- function(cl,v) {
  if (length(v) == 1) { # if only 1 te in cluster...
    return(v)
  } else if (!all(str_detect(v,"dtri|daur"))) { # if known repeat in cluster...
    if (any(str_detect(v,"daur")) & !any(str_detect(v,"dtri"))) {
      return(paste0("daur_",v[!str_detect(v,"dtri|daur")][1],"-like"))
    } else if (any(str_detect(v,"dtri")) & !any(str_detect(v,"daur"))) {
      return(paste0("dtri_",v[!str_detect(v,"dtri|daur")][1],"-like"))
    } else if (!any(str_detect(v,"daur|dtri"))) {
      return(paste0(v[!str_detect(v,"dtri|daur")][1],"-like"))
    } else {
      return(paste0("shared_",v[!str_detect(v,"dtri|daur")][1],"-like"))
    }
  } else if (xor(any(str_detect(v,"dtri")),any(str_detect(v,"daur")))) { # if exclusively 1 species in cluster ...
    spec <- str_extract(v,"daur|dtri") |> unique()
    stopifnot(length(spec)==1)
    return(sprintf("%s_clstr_%s",spec,cl))
  } else { # otherwise
    return(sprintf("shared_clstr_%s",cl))
  }
}

# group by cluster, get the ids, and then rename the cluster
tes <- tes |>
  group_by(clstr) |>
  summarise(ids = list(id),class=list(class),.groups = "drop") |>
  mutate(te = map2_chr(clstr,ids,rename_te_clusters)) |>
  unnest(c(ids,class))|>
  dplyr::relocate(te)

# now we need to classify the TEs according to a few potentially relevant categories
tes <- tes |>
  mutate(te_discovery_type = case_when((str_detect(te,"daur|dtri") & str_detect(te,"-like")) | (str_detect(te,"shared") & str_detect(te,"-like")) ~"KLTE", # single-species known-like te
                          str_detect(te,"daur|dtri")~"SNTE", # single-species novel te
                          str_detect(te,"shared_clstr")~"XNTE", # cross-species novel TE
                          T~"KLTE"))

# annotate by species
tes <- tes |>
  mutate(species = str_extract(ids,"daur|dtri")) |>
  mutate(species = replace_na(species,"known"))

# make a seprarate table for the classes
classes <- dplyr::select(tes,ids,class)

# now the almost final lookup table for the transposons
lkup <- tes |> dplyr::select(Orthogroup=te,species,gene_id = ids,te_discovery_type)

# ---------------------------------------------------------------------
# now we need to make the gtf/gff files for the transposons
# first we want one that is the same as the input gffs but with the correct names, so we can use it for
# visualization
# ---------------------------------------------------------------------

daur_ins <- read_gff(ifelse(exists('snakemake'),snakemake@input$daur,"results/earlgrey/daur_EarlGrey/daur_summaryFiles/daur.filteredRepeats.gff"))
dtri_ins <- read_gff(ifelse(exists('snakemake'),snakemake@input$dtri,"results/earlgrey/dtri_EarlGrey/dtri_summaryFiles/dtri.filteredRepeats.gff"))

# i noted that there are rare (single digit instances per species) which are not given family ids by earlgrey
# there is apparently no good programmatic way to determine which consensus earlgrey assigned them to. I keep them in but 
# add a dummy ID in case we really need to sort these out later
handle_eg_mislabel <- \(x) x |>
  mutate(Name = if_else(is.na(Name),sprintf("%s_EGerror",str_remove(type,".+\\/")),Name)) |>
  mutate(ID = if_else(is.na(ID),sprintf("%s_%s",Name,score),ID))

daur_ins <- daur_ins |> handle_eg_mislabel()
dtri_ins <- dtri_ins |> handle_eg_mislabel()


# the earlgrey repeatmasker output uppercases all TE ids, so we need to make a lookup to
# get the original ids that we actually want to use
te_fa <- Biostrings::readDNAStringSet(ifelse(exists('snakemake'),snakemake@input$te_fa,"results/earlgrey-renamed/earlgrey_denovo.fasta"))

uc_names <- names(te_fa) |> str_extract(".+(?=\\#)") %>%
  set_names(.,str_to_upper(.))

rename_earlgrey_records <- function(x,sp) { 
  #seqlevels(x) <- paste(sp, seqlevels(x), sep = "#1#") # this line would make it panSN-spec compliant
  x |>
    mutate(Name = if_else(str_detect(Name,"RND"),paste0(str_to_upper(sp),"_",Name),Name)) |>
    mutate(Name0 = Name) |>
    mutate(Name = map_chr(Name, ~replace_na(uc_names[.x],.x))) |>
    mutate(TE_ID=Name) |>
    dplyr::select(-Name0)
}

daur_ins <- rename_earlgrey_records(daur_ins,"daur") 
dtri_ins <- rename_earlgrey_records(dtri_ins,"dtri")

# add orthogroup to the te ranges
lkup_list <- lkup |> dplyr::select(gene_id,Orthogroup) |> deframe()

daur_ins$Orthogroup <- daur_ins$Name |> str_to_lower() |> map_chr(~lkup_list[.x])
dtri_ins$Orthogroup <- dtri_ins$Name |> str_to_lower() |> map_chr(~lkup_list[.x])

# ---------------------------------------------------------------------
# add trasncripts back to the lookup
ins_2_tx <- \(x,sp) x |>
  mutate(id = as.character(x)) |>
  filter(!type %in% c("Low_complexity","Simple_repeat")) |>
  as_tibble() |>
  dplyr::select(te=TE_ID,id) |>
  mutate(locus=id) |>
  mutate(transcript_id = paste0(te,"::",id)) |>
  dplyr::select(gene_id=te,transcript_id)

daur_ins2tx <- daur_ins |> ins_2_tx("daur")
dtri_ins2tx <- dtri_ins |> ins_2_tx("dtri")

lkup2 <- left_join(lkup,bind_rows(daur_ins2tx,dtri_ins2tx), by="gene_id")

# ---------------------------------------------------------------------
# but another that is gencode like, so we can cuse it for quantification
# ---------------------------------------------------------------------

# format TE gtf
reformat_te_gtf <- function(x) {
    x <- x |> 
      mutate(class = type) |>
      filter(!class %in% c("Simple_repeat","Low_complexity"))
    x <- x |>
      mutate(gene_id = TE_ID) |>
      mutate(transcript_id = paste0(gene_id,"::",as.character(x)))

    #x <- x |> select(transcript_id, gene_id, source, class, Orthogroup)

    genes <- mutate(x, type = "gene")
    exons <-  x |> mutate(type = "exon")
    tx <- x |> mutate(type = "transcript")

    bind_ranges(genes, tx, exons) |> sort() |> mutate(gene_type = "repeat")
}

daur_anno <- reformat_te_gtf(daur_ins)
dtri_anno <- reformat_te_gtf(dtri_ins)

# also make bed files for the TE insertions so it is easy to make a fasta file
# with the TE sequences for each insertion
daur_bed <- daur_anno |> filter(type == "gene") |> dplyr::select(name=transcript_id)
names(daur_bed) <- daur_bed$name

dtri_bed <- dtri_anno |> filter(type == "gene") |> dplyr::select(name=transcript_id)
names(dtri_bed) <- dtri_bed$name


write_tsv(lkup2,snakemake@output$tsv)
write_tsv(classes,snakemake@output$classes)
write_gff3(select(daur_ins,-ID),snakemake@output$daur_earlgrey_gff3)
write_gff3(select(dtri_ins,-ID),snakemake@output$dtri_earlgrey_gff3)
export(daur_anno,snakemake@output$daur_gtf,format="gtf")
export(dtri_anno,snakemake@output$dtri_gtf,format="gtf")
write_bed(daur_bed,snakemake@output$daur_bed)
write_bed(dtri_bed,snakemake@output$dtri_bed)
