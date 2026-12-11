#!/usr/bin/env Rscript
# Circular GTDB-Tk tree like the paper's Fig. 1; run after visualize.R

# Loading packages
suppressPackageStartupMessages({
  library("ape")
  library("ggtree")
  library("ggplot2")
  library("ggnewscale")
  library("dplyr")
  library("purrr")
  library("here")
})
source(here("2_visualization", "colors.R"))


# Loading data
tree <- here("1_pipeline", "results", "gtdbtk_infer", "gtdbtk.unrooted.tree") |>
  read.tree()
genomes <- here("2_visualization", "tables", "genomes_gtdb.csv") |>
  read.csv() |>
  filter(user_genome %in% tree$tip.label) |>
  select(user_genome, phylum, found_in)
stopifnot(nrow(genomes) == Ntip(tree))


## Tree helpers
midpoint_root <- function(tree) {
  tip_dist <- cophenetic(tree)
  ends <- which(tip_dist == max(tip_dist), arr.ind = TRUE)[1, ]
  path <- nodepath(tree, ends[1], ends[2])
  len <- 0
  for (k in 2:length(path)) {
    from <- path[k - 1]
    to <- path[k]
    e <- which(
      (tree$edge[, 1] == from & tree$edge[, 2] == to) |
        (tree$edge[, 1] == to & tree$edge[, 2] == from)
    )
    len <- len + tree$edge.length[e]
    if (len >= max(tip_dist) / 2) {
      break
    }
  }
  child <- tree$edge[e, 2]
  if (child <= Ntip(tree)) {
    outgroup <- tree$tip.label[child]
  } else {
    outgroup <- extract.clade(tree, child)$tip.label
  }
  root(tree, outgroup = outgroup, resolve.root = TRUE)
}

# Climb from a tip while the clade above it stays inside `tips`
single_phylum_node <- function(tree, tip, tips) {
  n <- which(tree$tip.label == tip)
  repeat {
    up <- tree$edge[tree$edge[, 2] == n, 1]
    if (length(up) == 0 || !all(extract.clade(tree, up)$tip.label %in% tips)) {
      break
    }
    n <- up
  }
  n
}

clade_size <- function(tree, n) {
  if (n <= Ntip(tree)) 1L else Ntip(extract.clade(tree, n))
}

tree <- tree |>
  midpoint_root() |>
  ladderize()


## Phylum colors
counts <- count(genomes, phylum, sort = TRUE)
top <- counts$phylum[1:8]
extra <- counts |>
  filter(n >= 10, !phylum %in% top) |>
  pull(phylum)
phylum_palette <- c(
  setNames(PAL[1:8], top),
  setNames(c("#333333", "#555555", "#808080")[seq_along(extra)], extra),
  Other = PAL[9]
)
genomes <- genomes |>
  mutate(group = if_else(phylum %in% c(top, extra), phylum, "Other"))


## Labelled clades
clades <- split(genomes$user_genome, genomes$phylum) |>
  keep(function(tips) length(tips) >= 10) |>
  imap(function(tips, phylum) {
    nodes <- tips |>
      map_int(function(t) single_phylum_node(tree, t, tips)) |>
      unique()
    size <- map_int(nodes, function(n) clade_size(tree, n))
    tibble(node = nodes[which.max(size)], n = max(size), name = phylum)
  }) |>
  list_rbind() |>
  filter(n >= 10) |>
  mutate(col = phylum_palette[name])

# Legend order - clockwise from the top of circular tree
tip_pos <- match(
  seq_len(Ntip(tree)),
  tree$edge[tree$edge[, 2] <= Ntip(tree), 2]
)
clockwise <- clades |>
  mutate(
    mid = map_dbl(node, function(n) {
      tips <- extract.clade(tree, n)$tip.label
      mean(range(tip_pos[match(tips, tree$tip.label)]))
    }),
    angle = (360 * (mid - 0.5) / Ntip(tree) + 90) %% 360
  ) |>
  arrange(angle) |>
  pull(name)
phylum_palette <- phylum_palette[c(clockwise, "Other")]
stopifnot(setequal(names(phylum_palette), c(top, extra, "Other")))


## ggtree
tree <- groupOTU(
  tree,
  split(genomes$user_genome, genomes$group),
  group_name = "group"
)
p <- ggtree(
  tree,
  layout = "circular",
  branch.length = "none",
  aes(color = group),
  linewidth = 0.4
) %<+%
  select(genomes, user_genome, found_in) +
  scale_color_manual(
    values = c(phylum_palette, "0" = "gray55"),
    breaks = names(phylum_palette),
    name = "Phylum"
  ) +
  theme(
    legend.position = "right",
    plot.margin = margin(-50, 4, -50, -50),
    legend.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 13)
  )

ring <- genomes |>
  select(user_genome, found_in) |>
  tibble::column_to_rownames("user_genome")
p <- gheatmap(
  p,
  ring,
  offset = 0.5,
  width = 0.06,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    values = CL,
    breaks = names(CL),
    labels = c("Low O₂ only", "High O₂ only", "Both"),
    name = "Found in"
  )

# A colored arc outside the ring for each clade
clades$blank <- ""
p <- p +
  guides(color = guide_legend(override.aes = list(linewidth = 3))) +
  new_scale_color() +
  geom_cladelab(
    data = clades,
    mapping = aes(node = node, label = blank, color = I(col)),
    offset = 4.5,
    barsize = 1.5,
    fontsize = 0
  )

ggsave(
  here("2_visualization", "figures", "tree_ggtree.png"),
  p,
  width = 10,
  height = 6.9,
  dpi = 300,
  bg = "white"
)

ggsave(
  here("2_visualization", "figures", "tree_ggtree.pdf"),
  p,
  width = 10,
  height = 6.9,
  device = cairo_pdf
)
