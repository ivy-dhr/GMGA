# 基于 function_input_2098.tsv（或其 gzip 压缩版）绘制功能热图
# 输入中的 Completeness、Contamination 仅用于质量筛选的上游记录，
# 本脚本不使用它们，也不会展示在热图中。

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript function_analyze.R [input.tsv[.gz]] [outdir]")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else sys.frame(1)$ofile
script_dir <- dirname(script_file)
results_dir <- file.path(script_dir, "..", "..", "workflow", "04_functional_annotation", "results")
input_file <- file.path(results_dir, "function_input_2098.tsv")
if (length(args)) {
  input_file <- args[1]
} else if (!file.exists(input_file)) {
  input_file <- paste0(input_file, ".gz")
}
if (!file.exists(input_file)) stop("Missing heatmap input: ", input_file)
if (!requireNamespace("pheatmap", quietly = TRUE)) stop("Install the R package pheatmap.")
outdir <- if (length(args) == 2L) args[2] else script_dir
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
output_pdf <- file.path(outdir, "function_heatmap.pdf")
output_png <- file.path(outdir, "function_heatmap.png")
output_summary <- file.path(outdir, "function_heatmap_summary.tsv")

# Sum counts in batches so the full protein-count table need not fit in memory.
summarize_input <- function(path) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "rt", encoding = "UTF-8") else file(path, "rt", encoding = "UTF-8")
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]
  required <- c("user_genome", "d", "p", "Completeness", "Contamination",
                "KEGG_ko", "Category", "Subcategory", "count")
  if (!all(required %in% header)) stop("Missing columns: ", paste(setdiff(required, header), collapse = ", "))
  groups <- c("d", "p", "Category", "Subcategory")
  classes <- ifelse(header %in% c(groups, "count"), "character", "NULL")
  partial <- list()
  repeat {
    lines <- readLines(con, n = 50000L)
    if (!length(lines)) break
    dat <- read.delim(text = lines, header = FALSE, col.names = header, colClasses = classes,
                      sep = "\t", quote = "", comment.char = "", check.names = FALSE,
                      na.strings = c("", "NA", "NaN"))
    dat[groups] <- lapply(dat[groups], trimws)
    dat$count <- suppressWarnings(as.numeric(dat$count))
    keep <- complete.cases(dat) & is.finite(dat$count) & Reduce(`&`, lapply(dat[groups], nzchar))
    if (any(!keep)) warning(sum(!keep), " incomplete or invalid rows skipped in this batch.")
    if (any(keep)) partial[[length(partial) + 1L]] <- aggregate(
      count ~ d + p + Category + Subcategory, data = dat[keep, ], FUN = sum)
  }
  if (!length(partial)) stop("No usable heatmap rows.")
  aggregate(count ~ d + p + Category + Subcategory, data = do.call(rbind, partial), FUN = sum)
}
agg <- summarize_input(input_file)
write.table(
  agg[order(agg$Category, agg$Subcategory, agg$d, agg$p), ],
  file = output_summary,
  sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8"
)

# 行 = Subcategory；列 = Phylum；值 = count。
# Category 作为 pheatmap 的左侧行注释，Subcategory 作为热图行名。
mat_df <- aggregate(count ~ Subcategory + p, data = agg, FUN = sum, na.rm = TRUE)
mat <- xtabs(count ~ Subcategory + p, data = mat_df)
mat_log <- log10(as.matrix(mat) + 1)

row_category <- unique(agg[, c("Subcategory", "Category")])
row_category <- row_category[match(rownames(mat_log), row_category$Subcategory), , drop = FALSE]
annotation_row <- data.frame(Category = row_category$Category)
rownames(annotation_row) <- row_category$Subcategory

col_domain <- unique(agg[, c("p", "d")])
col_domain <- col_domain[match(colnames(mat_log), col_domain$p), , drop = FALSE]
annotation_col <- data.frame(Domain = col_domain$d)
rownames(annotation_col) <- col_domain$p

row_order <- order(annotation_row$Category, rownames(annotation_row))
mat_log <- mat_log[row_order, , drop = FALSE]
annotation_row <- annotation_row[row_order, , drop = FALSE]

col_order <- order(annotation_col$Domain, rownames(annotation_col))
mat_log <- mat_log[, col_order, drop = FALSE]
annotation_col <- annotation_col[col_order, , drop = FALSE]

category_palette <- c(
  "Metabolism" = "#3C5488FF",
  "Genetic Information Processing" = "#00A087FF",
  "Environmental Information Processing" = "#E64B35FF",
  "Cellular Processes" = "#7E6148FF",
  "Organismal Systems" = "#6A3D9AFF",
  "Human Diseases" = "#B15928FF"
)
category_palette <- category_palette[unique(annotation_row$Category)]
domain_palette <- c("d__Bacteria" = "#4DBBD5FF", "d__Archaea" = "#F39B7FFF")
domain_palette <- domain_palette[unique(annotation_col$Domain)]
annotation_colors <- list(Category = category_palette, Domain = domain_palette)

category_rle <- rle(as.character(annotation_row$Category))
gaps_row <- cumsum(category_rle$lengths)
if (length(gaps_row) > 1) gaps_row <- gaps_row[-length(gaps_row)] else gaps_row <- NULL

heat_colors <- colorRampPalette(c(
  "#FFF5F0", "#FCAE91", "#FB6A4A", "#DE2D26",
  "#F7FBFF", "#6BAED6", "#2171B5", "#08306B"
))(100)

draw_heatmap_custom <- function() {
  if (!requireNamespace("grid", quietly = TRUE) || !requireNamespace("gtable", quietly = TRUE)) {
    stop("绘制左右标签需要 grid 和 gtable 包。", call. = FALSE)
  }

  # 参考代码的分组方式：Category 内按 Subcategory 排序，组间用空白分隔。
  ph <- pheatmap::pheatmap(
    mat_log,
    color = heat_colors,
    annotation_col = annotation_col,
    annotation_row = NULL,
    gaps_row = gaps_row,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    scale = "none",
    border_color = "grey90",
    fontsize = 9,
    fontsize_col = 8,
    angle_col = 45,
    cellwidth = 11,
    cellheight = 12,
    main = "Functional categories across phyla",
    legend = TRUE,
    labels_row = rep("", nrow(mat_log)),
    silent = TRUE
  )

  gt <- ph$gtable
  matrix_layout <- gt$layout[gt$layout$name == "matrix", , drop = FALSE]
  if (nrow(matrix_layout) != 1) stop("无法定位 pheatmap 的矩阵区域。", call. = FALSE)

  # 左侧 Category 分组色块：每种 Category 一个连续色块，组间保留白缝。
  # 这对应 ComplexHeatmap::anno_block 的效果；Category 文字不靠字体颜色区分。
  category_rows <- vapply(category_groups, function(x) x[ceiling(length(x) / 2)], integer(1))
  category_labels <- rep("", nrow(annotation_row))
  category_labels[category_rows] <- names(category_groups)
  category_strip_width <- 6
  gt <- gtable::gtable_add_cols(gt, grid::unit(category_strip_width, "mm"), pos = matrix_layout$l - 1)
  matrix_layout <- gt$layout[gt$layout$name == "matrix", , drop = FALSE]
  category_strip_col <- matrix_layout$l - 1
  # 直接复用 pheatmap 矩阵 grob 的 y/height 单位。
  # 这样每个 Category 小方块会与热图单元格严格对齐，并自动保留 gaps_row 的组间留白。
  matrix_grob <- gt$grobs[[which(gt$layout$name == "matrix")]]
  matrix_rect <- matrix_grob$children[[1L]]
  # 复用矩阵 grob 的整组 y/height 单位；R 4.6 的 unit_v2 可整体传入，
  # 不能逐元素下标。这样 pheatmap 的 gaps_row 留白会被原样保留。
  category_strip_grob <- grid::rectGrob(
    x = grid::unit(rep(0.5, nrow(mat_log)), "npc"),
    y = matrix_rect$y,
    width = grid::unit(rep(0.95, nrow(mat_log)), "npc"),
    height = matrix_rect$height,
    gp = grid::gpar(
      fill = unname(category_palette[as.character(annotation_row$Category)]),
      col = NA
    )
  )
  gt <- gtable::gtable_add_grob(
    gt, category_strip_grob,
    t = matrix_layout$t, b = matrix_layout$b,
    l = category_strip_col, r = category_strip_col,
    clip = "off", name = "category_blocks"
  )

  # Category 标签放在色块左侧，统一使用黑色粗体。
  left_width <- max(grid::convertWidth(grid::stringWidth(names(category_groups)), "mm", valueOnly = TRUE)) + 20
  gt <- gtable::gtable_add_cols(gt, grid::unit(left_width, "mm"), pos = category_strip_col - 1)
  matrix_layout <- gt$layout[gt$layout$name == "matrix", , drop = FALSE]
  left_col <- matrix_layout$l - 2
  left_grob <- grid::textGrob(
    category_labels,
    x = grid::unit(0.95, "npc"),
    y = grid::unit(seq(1 - 0.5 / nrow(mat_log), 0.5 / nrow(mat_log), length.out = nrow(mat_log)), "npc"),
    just = c("right", "center"),
    gp = grid::gpar(col = "black", fontsize = 7.5, fontface = "bold")
  )
  gt <- gtable::gtable_add_grob(gt, left_grob, t = matrix_layout$t, b = matrix_layout$b,
                                l = left_col, r = left_col, clip = "off", name = "category_left")

  # 右侧 Subcategory 标签：每一行严格对应热图中的一行。
  right_gap <- 8
  right_width <- max(grid::convertWidth(grid::stringWidth(row_subcategory), "mm", valueOnly = TRUE)) + 6
  gt <- gtable::gtable_add_cols(gt, grid::unit(right_gap, "mm"), pos = matrix_layout$r)
  matrix_layout <- gt$layout[gt$layout$name == "matrix", , drop = FALSE]
  gt <- gtable::gtable_add_cols(gt, grid::unit(right_width, "mm"), pos = matrix_layout$r + 1)
  matrix_layout <- gt$layout[gt$layout$name == "matrix", , drop = FALSE]
  right_col <- matrix_layout$r + 2
  right_grob <- grid::textGrob(
    row_subcategory,
    x = grid::unit(0, "npc"),
    y = grid::unit(seq(1 - 0.5 / nrow(mat_log), 0.5 / nrow(mat_log), length.out = nrow(mat_log)), "npc"),
    just = c("left", "center"),
    gp = grid::gpar(col = "black", fontsize = 8)
  )
  gt <- gtable::gtable_add_grob(gt, right_grob, t = matrix_layout$t, b = matrix_layout$b,
                                l = right_col, r = right_col, clip = "off", name = "subcategory_right")

  grid::grid.newpage()
  grid::grid.draw(gt)
}

# 初始稳定版本：使用 pheatmap 原生的行/列注释，不手工拼接 gtable。
# Category 和 Domain 均以色块显示；Completeness、Contamination 不进入热图。
draw_heatmap <- function() {
  pheatmap::pheatmap(
    mat_log,
    color = heat_colors,
    annotation_col = annotation_col,
    annotation_row = annotation_row,
    annotation_colors = annotation_colors,
    gaps_row = gaps_row,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    scale = "none",
    border_color = "grey90",
    fontsize = 9,
    fontsize_row = 8,
    fontsize_col = 8,
    angle_col = 45,
    cellwidth = 11,
    cellheight = 12,
    main = "Functional categories across phyla",
    legend = TRUE
  )
}

pdf(output_pdf, width = 18, height = 12, onefile = FALSE)
draw_heatmap()
dev.off()

png(output_png, width = 3600, height = 2400, res = 220)
draw_heatmap()
dev.off()

message("热图已生成：", normalizePath(output_pdf))
message("PNG 预览已生成：", normalizePath(output_png))
message("汇总数据已生成：", normalizePath(output_summary))
