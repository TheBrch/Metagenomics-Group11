#!/usr/bin/env Rscript
# Group 11 figures and tables (low vs high dissolved oxygen) - R version of visualize.py
#
# Run from anywhere:   Rscript 2_visualization/visualize.R
# Reads  : ../1_pipeline/results/  and  data/phenotypes.txt (ResFinder class table)
# Writes : figures/*.png  and  tables/*.csv
# Needs  : readr is NOT required; packages: dplyr, tidyr, ggplot2, stringr (see requirements_R.txt)

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(stringr)})

# ---- paths (script folder; override output folder with env var G11_OUT for testing)
args <- commandArgs(FALSE); f <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (exists("snakemake")) dirname(snakemake@scriptdir) else if (length(f)) dirname(dirname(normalizePath(f))) else getwd()
RES  <- file.path(HERE, "..", "1_pipeline", "results")
OUT  <- Sys.getenv("G11_OUT", HERE)
FIG <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE); dir.create(TAB, showWarnings = FALSE, recursive = TRUE)

# ---- sample labels: matched to the SRA titles of BioProject PRJNA1333415 by read count
SAMPLES <- c("SRR35571890", "SRR35571891", "SRR35571892", "SRR35571893", "SRR35571894")
COND <- c(SRR35571890 = "Low", SRR35571891 = "Low", SRR35571892 = "High", SRR35571893 = "High", SRR35571894 = "High")
source(file.path(HERE, "scripts", "colors.R"))
COLS <- unname(CL[COND[SAMPLES]])
LAB <- setNames(paste0(COND[SAMPLES], " O2 (", substring(SAMPLES, 9, 11), ")"), SAMPLES)
XL <- sub(" O2", "\nO2", unname(LAB))

theme_set(theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5, size = 13)))
save <- function(p, name, w, h) ggsave(file.path(FIG, name), p, width = w, height = h, dpi = 300, bg = "white")
wtab <- function(df, name, rn = TRUE) write.csv(df, file.path(TAB, name), row.names = rn)

# ---- helpers
mapstat <- function(path) {                      # KMA .mapstat: skip comment lines, header starts with "# refSequence"
  lines <- readLines(path, warn = FALSE)
  h <- which(startsWith(lines, "# refSequence"))[1]
  txt <- c(substring(lines[h], 3), lines[(h + 1):length(lines)])
  read.delim(text = paste(txt, collapse = "\n"), quote = "", comment.char = "", check.names = FALSE,
             stringsAsFactors = FALSE)
}
clr_pca <- function(counts, pseudo = 0.5) {      # counts: samples x features; CLR then PCA (SVD)
  L <- log(counts + pseudo)
  Cc <- L - rowMeans(L)                          # centre each sample (CLR)
  Z <- scale(Cc, center = TRUE, scale = FALSE)   # centre each feature
  s <- svd(Z)
  list(Z = s$u %*% diag(s$d), var = 100 * s$d^2 / sum(s$d^2))
}
pca_plot <- function(r, title, name) {
  d <- data.frame(PC1 = r$Z[, 1], PC2 = r$Z[, 2], s = SAMPLES, col = COLS)
  rx <- diff(range(d$PC1)); ry <- diff(range(d$PC2))
  hi <- d[3:5, ]
  p <- ggplot(d, aes(PC1, PC2)) + geom_point(size = 4.5, colour = d$col) +
    geom_text(data = d[1:2, ], aes(label = LAB[s]), hjust = 0, nudge_x = 0.03 * rx, nudge_y = 0.04 * ry, size = 11 / .pt) +
    annotate("text", x = mean(hi$PC1) - 0.05 * rx, y = mean(hi$PC2) + 0.06 * ry, label = "High O2 (892, 893, 894)",
             hjust = 1, size = 11 / .pt) +
    scale_x_continuous(expand = expansion(mult = 0.25)) + scale_y_continuous(expand = expansion(mult = 0.25)) +
    labs(x = sprintf("PC1 (%.0f%%)", r$var[1]), y = sprintf("PC2 (%.0f%%)", r$var[2]), title = title)
  save(p, name, 6.5, 5)
}
stackbar <- function(df, x, fill, y, cols, ylab, title, name, w = 8.5, h = 5, fs = 10) {
  p <- ggplot(df, aes(.data[[x]], .data[[y]], fill = .data[[fill]])) +
    geom_col(position = position_stack(reverse = TRUE), colour = "white", linewidth = 0.5, width = 0.65) +
    scale_fill_manual(values = cols) + labs(x = NULL, y = ylab, title = title, fill = NULL) +
    theme(legend.text = element_text(size = fs))
  save(p, name, w, h)
}
long_pct <- function(M, rn) {                    # features x samples matrix -> long data frame
  d <- as.data.frame(M); d$feature <- factor(rn, levels = rn)
  pivot_longer(d, all_of(SAMPLES), names_to = "s", values_to = "v") %>%
    mutate(x = factor(XL[match(s, SAMPLES)], levels = XL))
}

# ================================================================ read QC (NanoPlot)
qc <- do.call(rbind, lapply(SAMPLES, function(s) {
  ln <- readLines(file.path(RES, "nanoplot", s, paste0(s, "_NanoStats.txt")), warn = FALSE)[2:9]
  ln <- ln[grepl(":", ln, fixed = TRUE)]
  key <- trimws(sub(":.*$", "", ln)); val <- sub("^[^:]*:", "", ln)
  num <- function(k) as.numeric(gsub(",", "", trimws(val[key == k])))
  data.frame(sample = s, oxygen = COND[[s]], reads = as.integer(num("Number of reads")),
             Gbp = round(num("Total bases") / 1e9, 1), N50 = as.integer(num("Read length N50")),
             mean_Q = num("Mean read quality"))
}))

# ================================================================ bacterial rRNA (SILVA) = ALR denominator
rows <- list(); bac <- setNames(numeric(5), SAMPLES)
for (s in SAMPLES) {
  m <- mapstat(file.path(RES, "kma_silva", s, paste0(s, ".mapstat")))
  tax <- strsplit(sub("^[^ ]* ?", "", m$refSequence), ";", fixed = TRUE)   # text after the first space
  dom <- sapply(tax, `[`, 1); phy <- sapply(tax, `[`, 2)
  gen <- sapply(tax, function(t) if (length(t) > 5) t[6] else "NA")
  keep <- dom %in% c("Bacteria", "Archaea")
  rows[[s]] <- data.frame(s = s, domain = dom[keep], phylum = phy[keep], genus = gen[keep], n = m$fragmentCount[keep])
  bac[s] <- sum(m$fragmentCount[dom == "Bacteria"])
}
silva <- bind_rows(rows)

# ================================================================ AMR (ResFinder)
pheno <- read.delim(file.path(HERE, "data", "phenotypes.txt"), stringsAsFactors = FALSE, check.names = FALSE)[, 1:2]
names(pheno) <- c("gene", "class"); pheno <- distinct(pheno)
cls_of <- setNames(pheno$class, pheno$gene)
amr <- lapply(SAMPLES, function(s) { m <- mapstat(file.path(RES, "kma_resfinder", s, paste0(s, ".mapstat"))); setNames(m$fragmentCount, m$refSequence) })
genes <- sort(unique(unlist(lapply(amr, names))))
M <- t(sapply(amr, function(v) { x <- setNames(numeric(length(genes)), genes); x[names(v)] <- v; x }))
rownames(M) <- SAMPLES
cls <- cls_of[colnames(M)]; cls[is.na(cls)] <- "Unknown"
Cm <- t(rowsum(t(M), group = cls))               # samples x classes
Cm <- Cm[, order(colnames(Cm)), drop = FALSE]
wtab(M, "AMR_gene_counts.csv"); wtab(Cm, "AMR_class_counts.csv")
qc$AMR_genes <- as.integer(rowSums(M > 0)); qc$AMR_fragments <- as.integer(rowSums(M))
qc$bacterial_rRNA_fragments <- as.integer(bac[SAMPLES]); qc$ALR_total <- log(rowSums(M) / bac[SAMPLES])
wtab(qc, "sample_summary.csv", rn = FALSE)

d <- data.frame(x = factor(XL, levels = XL), v = qc$ALR_total)
p <- ggplot(d, aes(x, v)) + geom_col(fill = COLS, width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", v)), vjust = -0.6, colour = "white") +
  labs(x = NULL, y = "ALR: ln(AMR / bacterial rRNA)", title = "Total AMR abundance")
save(p, "AMR_ALR_total.png", 7, 4.5)

top <- names(sort(colSums(Cm), decreasing = TRUE))[1:6]
A <- log((Cm[, top] + 0.5) / bac[SAMPLES])
d <- as.data.frame(A); d$s <- SAMPLES
d <- pivot_longer(d, all_of(top), names_to = "cls", values_to = "v") %>%
  mutate(cls = factor(cls, levels = top), s = factor(LAB[s], levels = unname(LAB)))
p <- ggplot(d, aes(cls, v, fill = s)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = setNames(SHADES, unname(LAB))) +
  scale_x_discrete(labels = function(x) str_wrap(x, 16)) +
  labs(x = NULL, y = "ALR: ln(class / bacterial rRNA)", title = "AMR abundance by antibiotic class", fill = NULL) +
  theme(axis.text.x = element_text(size = 10), legend.text = element_text(size = 10))
save(p, "AMR_ALR_by_class.png", 9.5, 5)

r <- clr_pca(M); pca_plot(r, "AMR genes, CLR + PCA", "AMR_CLR_PCA.png")

# ================================================================ microbes (KMA + SILVA)
Ph <- silva %>% group_by(phylum, s) %>% summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = s, values_from = n, values_fill = 0)
Ph <- as.data.frame(Ph); rownames(Ph) <- Ph$phylum; Ph <- as.matrix(Ph[, SAMPLES])
Pp <- 100 * sweep(Ph, 2, colSums(Ph), "/")
tp <- names(sort(rowMeans(Pp), decreasing = TRUE))[1:8]
Tm <- rbind(Pp[tp, ], Other = 100 - colSums(Pp[tp, ])); wtab(Tm, "silva_phyla_percent.csv")
d <- long_pct(Tm, rownames(Tm))
stackbar(d, "x", "feature", "v", PAL[seq_len(nrow(Tm))] |> setNames(rownames(Tm)),
         "% of 16S/18S/23S rRNA fragments", "Phyla (KMA + SILVA)", "SILVA_phyla.png")

named <- silva %>% filter(!grepl("uncultured|unidentified|metagenome|NA$", genus))
Ge <- named %>% group_by(genus, s) %>% summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = s, values_from = n, values_fill = 0)
Ge <- as.data.frame(Ge); rownames(Ge) <- Ge$genus; Ge <- as.matrix(Ge[, SAMPLES]); wtab(Ge, "silva_genus_counts.csv")
Gp <- 100 * sweep(Ge, 2, colSums(Ge), "/")
tg <- names(sort(rowMeans(Gp), decreasing = TRUE))[1:12]
d <- as.data.frame(Gp[tg, ]); d$genus <- factor(tg, levels = rev(tg))
d <- pivot_longer(d, all_of(SAMPLES), names_to = "s", values_to = "v") %>% mutate(s = factor(LAB[s], levels = unname(LAB)))
latin <- function(x) parse(text = ifelse(grepl("^[A-Z][a-z]+$", x), sprintf('italic("%s")', x),   # placeholders (OLB12) stay upright
  ifelse(startsWith(x, "Candidatus "), sprintf('italic("Candidatus")*" %s"', sub("^Candidatus ", "", x)), sprintf('"%s"', x))))
p <- ggplot(d, aes(genus, v, fill = s)) + geom_col(position = position_dodge(width = 0.8), width = 0.8) + coord_flip() +
  scale_x_discrete(labels = latin) +
  scale_fill_manual(values = setNames(SHADES, unname(LAB))) +
  labs(x = NULL, y = "% of named-genus fragments", title = "Top 12 genera (KMA + SILVA)", fill = NULL) +
  theme(axis.text.y = element_text(size = 10), legend.text = element_text(size = 9))
save(p, "SILVA_top_genera.png", 8.5, 5)
r <- clr_pca(t(Ge)[SAMPLES, ]); pca_plot(r, "Genus composition, CLR + PCA", "SILVA_genus_CLR_PCA.png")

# ================================================================ microbes (Kraken2, phylum)
ph <- list()
for (s in SAMPLES) {
  k <- read.delim(file.path(RES, "kraken2", paste0(s, "_kraken2.report")), header = FALSE, quote = "", stringsAsFactors = FALSE,
                  col.names = c("pct", "clade", "direct", "rank", "tax", "name"), colClasses = c(rep("numeric", 3), rep("character", 3)))
  k$name <- trimws(k$name); root <- k$clade[k$name == "root"][1]
  kp <- k[k$rank == "P", ]; ph[[s]] <- setNames(100 * kp$clade / root, kp$name)
}
allp <- sort(unique(unlist(lapply(ph, names))))
K <- sapply(SAMPLES, function(s) { x <- setNames(numeric(length(allp)), allp); x[names(ph[[s]])] <- ph[[s]]; x })
tk <- names(sort(rowMeans(K), decreasing = TRUE))[1:6]
K2 <- rbind(K[tk, ], "Other / no phylum" = 100 - colSums(K[tk, ])); wtab(K2, "kraken2_phyla_percent.csv")
d <- long_pct(K2, rownames(K2))
stackbar(d, "x", "feature", "v", PAL[seq_len(nrow(K2))] |> setNames(rownames(K2)),
         "% of classified reads", "Phyla (Kraken2, minikraken2)", "Kraken2_phyla.png")

# ================================================================ bin quality (CheckM2)
q <- read.delim(file.path(RES, "checkm", "quality_report.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
q$sample <- substr(q$Name, 1, 11); q$oxygen <- COND[q$sample]
q$quality <- ifelse(q$Completeness > 90 & q$Contamination < 5, "High",
             ifelse(q$Completeness >= 50 & q$Contamination < 10, "Medium", "Low"))
B <- table(factor(q$sample, levels = SAMPLES), factor(q$quality, levels = c("High", "Medium", "Low")))
B <- as.data.frame.matrix(B); wtab(B, "bins_per_sample.csv")
d <- B; d$x <- factor(XL, levels = XL); d$tot <- rowSums(B)
dl <- pivot_longer(d, c(High, Medium, Low), names_to = "quality", values_to = "n") %>%
  mutate(quality = factor(paste(quality, "quality"), levels = paste(c("High", "Medium", "Low"), "quality")))
p <- ggplot(dl, aes(x, n, fill = quality)) +
  geom_col(position = position_stack(reverse = TRUE), colour = "white", width = 0.65) +
  geom_text(data = d, aes(x, tot + 15, label = tot), inherit.aes = FALSE, vjust = 0) +
  scale_fill_manual(values = setNames(c("#104281", "#2a78d6", "#9ec5f4"), levels(dl$quality))) +
  labs(x = NULL, y = "Number of bins", title = "Bin quality (CheckM2)", fill = NULL) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1))
save(p, "bins_quality.png", 7.5, 4.8)

dd <- q %>% filter(oxygen %in% c("High", "Low")) %>%
  mutate(lab = factor(sprintf("%s O2 (n=%d)", oxygen, ave(seq_along(oxygen), oxygen, FUN = length)), levels = unique(sprintf("%s O2 (n=%d)", oxygen, ave(seq_along(oxygen), oxygen, FUN = length)))))
nlab <- sapply(c("High", "Low"), function(k) sprintf("%s O2 (n=%d)", k, sum(q$oxygen == k)))
dd$grp <- factor(nlab[dd$oxygen], levels = nlab); dd <- dd[order(dd$grp), ]
p <- ggplot(dd, aes(Completeness, Contamination, colour = grp)) + geom_point(size = 1, alpha = 0.45) +
  geom_vline(xintercept = 90, colour = "#555555", linewidth = 0.4, linetype = "dashed") +
  geom_hline(yintercept = 5, colour = "#555555", linewidth = 0.4, linetype = "dashed") +
  scale_colour_manual(values = setNames(unname(CL[c("High", "Low")]), nlab)) + coord_cartesian(ylim = c(0, 30)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "Completeness (%)", y = "Contamination (%)", title = "CheckM2 bin quality", colour = NULL)
save(p, "bins_completeness_vs_contamination.png", 6.5, 5)

# ================================================================ genomes: GTDB-Tk names, novelty, overlap (dRep)
gf <- Sys.glob(file.path(RES, "gtdbtk", "classify", "*summary.tsv"))
g <- bind_rows(lapply(gf, function(f) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character", quote = "")))
g$genome <- paste0(g$user_genome, ".fa")
tx <- do.call(rbind, lapply(strsplit(g$classification, ";", fixed = TRUE), function(t) c(t, rep(NA, 7))[1:7]))
colnames(tx) <- c("d", "p", "c", "o", "f", "g", "s"); g <- cbind(g, as.data.frame(tx, stringsAsFactors = FALSE))
cdb <- read.csv(file.path(RES, "drep", "data_tables", "Cdb.csv"), stringsAsFactors = FALSE)
cdb$oxygen <- COND[substr(cdb$genome, 1, 11)]
cl_tab <- cdb %>% group_by(secondary_cluster) %>% summarise(found_in = if (n_distinct(oxygen) > 1) "Both" else oxygen[1], .groups = "drop")
wdb <- read.csv(file.path(RES, "drep", "data_tables", "Wdb.csv"), stringsAsFactors = FALSE)
names(wdb)[names(wdb) == "cluster"] <- "secondary_cluster"
g <- g %>% left_join(wdb[, c("genome", "secondary_cluster")], by = "genome") %>% left_join(cl_tab, by = "secondary_cluster")
g$phylum <- substring(g$p, 4); g$genus <- substring(g$g, 4); g$species <- substring(g$s, 4)
g$phylum[is.na(g$phylum)] <- ""; g$genus[is.na(g$genus)] <- ""; g$species[is.na(g$species)] <- ""
g$name_level <- ifelse(g$species != "", "Named species", ifelse(g$genus != "", "Novel species candidate", "Novel genus or higher candidate"))
g <- g %>% left_join(q[, c("Name", "Completeness", "Contamination", "quality")], by = c("user_genome" = "Name"))
write.csv(g, file.path(TAB, "genomes_gtdb.csv"), row.names = FALSE)

ovt <- table(factor(g$phylum), factor(g$found_in, levels = c("Low", "Both", "High")))   # rows with no found_in are dropped
ov <- as.data.frame.matrix(ovt); ov$n <- rowSums(ov)
ov <- ov[order(-ov$n), ][1:min(10, nrow(ov)), ]; wtab(ov, "overlap_by_phylum.csv")
d <- ov; d$phylum <- factor(rownames(ov), levels = rev(rownames(ov)))
dl <- pivot_longer(d, c(Low, Both, High), names_to = "k", values_to = "v") %>%
  mutate(k = factor(c(Low = "Low O2 only", Both = "Both", High = "High O2 only")[k], levels = c("Low O2 only", "Both", "High O2 only")))
p <- ggplot(dl, aes(phylum, v, fill = k)) + geom_col(position = position_stack(reverse = TRUE), colour = "white") + coord_flip() +
  scale_fill_manual(values = setNames(unname(CL[c("Low", "Both", "High")]), levels(dl$k))) +
  labs(x = NULL, y = "Genome clusters (species level, 95% ANI)", title = "Phyla: clusters found in Low, High or both", fill = NULL)
save(p, "genomes_overlap_by_phylum.png", 8.5, 5)

lv <- c("Named species", "Novel species candidate", "Novel genus or higher candidate")
nv <- as.data.frame.matrix(table(factor(g$found_in, levels = c("Low", "Both", "High")), factor(g$name_level, levels = lv)))
wtab(nv, "novelty_by_overlap.csv")
d <- nv; d$x <- factor(c("Low O2 only", "Both", "High O2 only"), levels = c("Low O2 only", "Both", "High O2 only"))
dl <- pivot_longer(d, all_of(lv), names_to = "k", values_to = "v") %>% mutate(k = factor(k, levels = lv))
p <- ggplot(dl, aes(x, v, fill = k)) + geom_col(position = position_stack(reverse = TRUE), colour = "white", width = 0.6) +
  scale_fill_manual(values = setNames(c("#1baf7a", "#eda100", "#c24d86"), lv)) +
  labs(x = NULL, y = "Genome clusters", title = "Named vs novel (GTDB-Tk)", fill = NULL) + theme(legend.text = element_text(size = 10))
save(p, "genomes_named_vs_novel.png", 7.5, 4.5)

print(qc, row.names = FALSE); print(B); print(nv)
cat("clusters:", nrow(g), "| archaea:", sum(g$d == "d__Archaea", na.rm = TRUE), "| phyla:", n_distinct(g$phylum[g$phylum != ""]),
    "| found_in:", paste(names(table(g$found_in)), table(g$found_in), collapse = ", "), "\n")
