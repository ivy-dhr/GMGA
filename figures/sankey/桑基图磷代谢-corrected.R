suppressMessages({
  library(ggplot2)
  library(ggsankeyfier)
  library(RColorBrewer)
  library(dplyr)
})

# =====================================================================
# 磷代谢桑基图 (修正版): Phylum -> Function -> Gene (phoD / phoA / pstB)
# 输入: P_metabolism_phylum_gene_2098.csv  (列: phylum, function, gene, n_MAGs, gene_copies)
# 说明: 不用 readr (其 tzdb.dll 被本机应用控制策略拦截), 改用基础 read.csv。
# =====================================================================

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
dir_path <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
in_path <- file.path(dir_path, "P_metabolism_phylum_gene_2098.csv")
stopifnot(file.exists(in_path))

# ---- 读数据 ----
df <- read.csv(in_path, check.names = FALSE, stringsAsFactors = FALSE)
names(df)[names(df) == "function"] <- "func"   # "function" 是 R 保留字, 先改名
df <- df %>% dplyr::select(D = phylum, H = func, M = gene, counts = n_MAGs)

# ---- Top15 门, 其余 Others ----
top15_D <- df %>%
  dplyr::group_by(D) %>%
  dplyr::summarise(s = sum(counts), .groups = "drop") %>%
  dplyr::arrange(desc(s)) %>%
  dplyr::slice_head(n = 15) %>%
  dplyr::pull(D)
df <- df %>% dplyr::mutate(D = if_else(D %in% top15_D, D, "Others"))

# ---- 层顺序 (Others 置底, 与你原脚本 c("Others", non_others) 一致) ----
D_levels <- c("Others", setdiff(sort(unique(df$D)), "Others"))
H_levels <- c("Alkaline phosphatase", "Phosphate transport")
M_levels <- c("phoD", "phoA", "pstB")
df <- df %>%
  dplyr::mutate(D = factor(D, levels = D_levels),
                H = factor(H, levels = H_levels),
                M = factor(M, levels = M_levels))

# ---- 分段构建 Sankey 数据 ----
tab_DH <- df %>% dplyr::group_by(D, H) %>% dplyr::summarise(counts = sum(counts), .groups = "drop") %>%
  dplyr::mutate(edge_id = row_number())
df1 <- dplyr::bind_rows(
  tab_DH %>% dplyr::transmute(stage = "Phylum (Others)", node = D, counts, edge_id, connector = "from"),
  tab_DH %>% dplyr::transmute(stage = "Pathway", node = H, counts, edge_id, connector = "to")
) %>% dplyr::mutate(stage = factor(stage, levels = c("Phylum (Others)", "Pathway", "Gene Symbol")))

tab_HM <- df %>% dplyr::group_by(H, M) %>% dplyr::summarise(counts = sum(counts), .groups = "drop") %>%
  dplyr::mutate(edge_id = row_number() + max(tab_DH$edge_id))
df2 <- dplyr::bind_rows(
  tab_HM %>% dplyr::transmute(stage = "Pathway", node = H, counts, edge_id, connector = "from"),
  tab_HM %>% dplyr::transmute(stage = "Gene Symbol", node = M, counts, edge_id, connector = "to")
) %>% dplyr::mutate(stage = factor(stage, levels = c("Phylum (Others)", "Pathway", "Gene Symbol")))

pos <- position_sankey(width = 0.08, order = "as_is", v_space = "auto")

# ---- 配色 (同原图三色) ----
col_L1 <- "#224B5E"; col_L2 <- "#E09351"; col_L3 <- "#6D2F20"
nodes_D <- df1 %>% dplyr::filter(stage == "Phylum (Others)") %>% dplyr::pull(node) %>% unique() %>% as.character()
nodes_H <- H_levels
nodes_M <- M_levels
non_others <- setdiff(nodes_D, "Others")
pal_D <- colorRampPalette(c(col_L1, "#9FB7C6"))(length(non_others))
pal_H <- colorRampPalette(c(col_L2, "#F0C48A"))(length(nodes_H))
pal_M <- colorRampPalette(c(col_L3, "#C89A8E"))(length(nodes_M))
cols <- c(setNames(pal_D, non_others),
          setNames(pal_H, nodes_H),
          setNames(pal_M, nodes_M))
if ("Others" %in% nodes_D) cols <- c(cols, Others = "#BDBDBD")

# ---- 绘图 ----
p <- ggplot(data = df1, aes(x = stage, y = counts, group = node, edge_id = edge_id, connector = connector)) +
  geom_sankeynode(aes(fill = node), color = NA, linewidth = 0, position = pos) +
  geom_sankeyedge(aes(fill = node), position = pos, alpha = 0.75) +
  geom_sankeynode(data = df2, aes(fill = node), color = NA, linewidth = 0, position = pos) +
  geom_sankeyedge(data = df2, aes(fill = node), position = pos, alpha = 0.75) +
  geom_text(data = df1 %>% dplyr::filter(connector == "from"), aes(label = node),
            stat = "sankeynode", position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.15),
            hjust = 0, size = 5) +
  geom_text(data = df1 %>% dplyr::filter(connector == "to"), aes(label = node),
            stat = "sankeynode", position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.12),
            hjust = 0, size = 5) +
  geom_text(data = df2 %>% dplyr::filter(connector == "to"), aes(label = node),
            stat = "sankeynode", position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.08),
            hjust = 0, size = 4.5, fontface = "italic") +
  ggtitle("HD Sankey: Phosphorus Metabolism") +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = cols) +
  scale_x_discrete(expand = expansion(mult = c(0.15, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18, margin = margin(b = 0)),
        plot.margin = margin(t = 2, r = 3, b = 2, l = 3, unit = "cm"),
        legend.position = "none",
        axis.text.x = element_text(size = 18, face = "bold", margin = margin(t = 0)))

out_png <- file.path(dir_path, "Sankey_microbeTop15_Phosphorus Metabolism_4x3rev_corrected.png")
out_pdf <- file.path(dir_path, "Sankey_microbeTop15_Phosphorus Metabolism_4x3rev_corrected.pdf")
ggsave(out_png, p, width = 12, height = 9, dpi = 600)
ggsave(out_pdf, p, width = 12, height = 9)
