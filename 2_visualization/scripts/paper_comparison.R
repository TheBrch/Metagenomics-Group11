#!/usr/bin/env Rscript
# Our genomes (>= 75 % complete, as in the paper) matched to the paper's MAGs
# by species or genus; run after visualize.R

# Loading packages
suppressPackageStartupMessages({
  library("tidyverse")
  library("readxl")
  library("here")
})
source(here("2_visualization", "scripts", "colors.R"))


# Loading data
paper_path <- here("2_visualization", "data", "LACSD_MAGs_Characteristics.xlsx")
paper_url <- "https://figshare.com/ndownloader/files/59183915"
download_paper <- insistently(
  function() {
    download.file(paper_url, paper_path, mode = "wb")
    stopifnot(file.size(paper_path) > 0)
  },
  rate = rate_delay(5, max_times = 3)
)

if (!isTRUE(file.size(paper_path) > 0)) {
  download_paper()
}
paper <- read_excel(paper_path, sheet = "LACSD_MAGS")
genomes <- here("2_visualization", "tables", "genomes_gtdb.csv") |>
  read.csv() |>
  filter(Completeness >= 75)


## Matching
# Accession without GCA/GCF prefix and version
accession <- function(x) {
  sub("^G[CF]{2}_([0-9]+)\\..*$", "\\1", x)
}
genus_of <- function(classification) {
  sub(".*;g__([^;]*);.*", "\\1", classification)
}

paper_species <- paper$`Fastani reference genome` |>
  na.omit() |>
  accession()
paper_genera <- setdiff(genus_of(paper$Classification), "")

match_levels <- c("Same species", "Same genus", "Not in paper")
genomes <- genomes |>
  mutate(
    match = case_when(
      accession(closest_genome_reference) %in% paper_species ~ match_levels[1],
      genus != "" & genus %in% paper_genera ~ match_levels[2],
      .default = match_levels[3]
    ),
    match = factor(match, levels = match_levels)
  )

genomes |>
  select(user_genome, phylum, found_in, match) |>
  write.csv(
    here("2_visualization", "tables", "paper_comparison.csv"),
    row.names = FALSE
  )

message(
  "Our genomes: ", nrow(genomes), "; ",
  paste(names(table(genomes$match)), table(genomes$match), collapse = ", "),
  "\nPaper species we also recovered: ",
  sum(unique(paper_species) %in% accession(genomes$closest_genome_reference)),
  " of ", n_distinct(paper_species)
)


## Bar chart per phylum
top <- count(genomes, phylum, sort = TRUE)$phylum[1:8]
plot_data <- genomes |>
  mutate(
    phylum = if_else(phylum %in% top, phylum, "Other"),
    phylum = factor(phylum, levels = rev(c(top, "Other")))
  ) |>
  count(phylum, match)

p <- ggplot(plot_data, aes(x = n, y = phylum, fill = match)) +
  geom_col(
    position = position_stack(reverse = TRUE),
    color = "white",
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = setNames(c("#9e3d12", CL[["High"]], PAL[9]), match_levels),
    name = NULL
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Genomes (≥ 75 % complete)", y = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position = "top")

ggsave(
  here("2_visualization", "figures", "paper_comparison.png"),
  p,
  width = 7,
  height = 4.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  here("2_visualization", "figures", "paper_comparison.pdf"),
  p,
  width = 7,
  height = 4.5,
  device = cairo_pdf
)
