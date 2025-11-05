library(tidyverse)
library(plyranges)

##
# script gets density of each TE family in `tw`-width windows across the genome
# exports as bw and table for plotting
##


sl <- read_tsv(ifelse(exists("snakemake"),snakemake@input$fai,"../DtriDaurPBAsm/results/DtriDaurPBAsm_bundle/assembly/final/daur/daur_genome.nonPanSN.fasta.fai"),
               col_names =c("chr","seqlen"),
               col_select = 1:2) |>
  deframe()

tw <-20000

gr <- read_gff(ifelse(exists("snakemake"),snakemake@input$tes,"results/earlgrey-renamed/daur.earlgrey.gtf")) |> 
  filter(!type %in% c("Simple_repeat","Low_complexity","Satellite")) |>
  sort()

seqlengths(gr) <- sl[seqlevels(gr)]

# get with of each feature - will use this to calc bp per window covered by each te
gr <- mutate(gr, width_feat = width)

query <- GenomicRanges::tileGenome(seqlengths(gr)[seqnames(gr)@values], 
                                   tilewidth = tw, cut.last.tile.in.chrom = TRUE)

query$block_id <- 1:length(query)

# now overlap with different feature classes
query_counts <- query |>
  join_overlap_left(gr)

# get n_bp per window covered by - minor inexactness when a feature spans a window boundary
# but this is for an overview anyway
query_counts <- query_counts |>
  plyranges::group_by(block_id, TE_ID) |>
  plyranges::reduce_ranges(n=sum(width_feat) |> replace_na(0)) |>
  ungroup() |>
  filter(!is.na(TE_ID))

query_density <- query_counts |> mutate(score = n/width)

df <- query_density |> as_tibble() |>
  mutate(region_id = as.character(query_density)) |>
  dplyr::select(region_id,chr=seqnames,start,end,TE_ID,score,n,block_id) |>
  mutate(region_id=fct_reorder(region_id,block_id))

write_tsv(df,snakemake@output$tsv)

bws <- split(query_density,query_density$TE_ID)

# write_bigwig() and export.bw() errors when there are 2 or fewer bins to write
# these are potentially not interesting to look at density-wise anyway
bws <- bws[bws |> map_lgl(~length(.x)>2)]

odir <- snakemake@output$odir
#odir <- "~/Downloads/bws/"


dir.create(odir,showWarnings = F, recursive = T)
for (te in names(bws)) {
  print(te)
  fl <- sprintf("%s/%s.bw",odir,te)
  write_bigwig(bws[[te]],fl)
}


