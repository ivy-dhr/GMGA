library(ggplot2)
library(dplyr)
library(ggsankeyfier)
library(RColorBrewer)
library(readr)

# -----------------------
# 0) 路径
# -----------------------
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
dir_path <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
in_path <- file.path(dir_path, "fb.nitro.csv")
stopifnot(file.exists(in_path))
gene_data_path <- file.path(dir_path, "fun_key_genedataS7_cleaned.csv")
stopifnot(file.exists(gene_data_path))

# -----------------------
# 1) 读数据
# -----------------------
df_raw <- readr::read_csv(in_path, show_col_types = FALSE) %>%
  as.data.frame(check.names = FALSE)
df_gene <- readr::read_csv(gene_data_path, show_col_types = FALSE) %>%
  as.data.frame(check.names = FALSE)

# -----------------------
# 2) 取 D / H / M 列
# -----------------------
if (all(c("D", "H", "M") %in% colnames(df_raw))) {
  df <- df_raw %>% dplyr::select(D, H, M)
} else {
  stopifnot(ncol(df_raw) >= 13)
  df <- df_raw[, c(4, 8, 13)]
  colnames(df) <- c("D", "H", "M")
}
df <- df %>% 
  mutate(across(everything(), ~ trimws(as.character(.)))) %>%
  filter(if_all(everything(), ~ !is.na(.) & . != ""))

# -----------------------
# 3) D 列 Top10，其余 = Others
# -----------------------
top15_D <- df %>% count(D, sort = TRUE) %>% slice_head(n = 15) %>% pull(D)
df2 <- df %>% 
  mutate(D = if_else(D %in% top15_D, D, "Others"))
# 三元组合计数
df_cnt <- df2 %>% count(D, H, M, name = "counts")

# -----------------------
# 3.5) Gene Symbol 层按照指定顺序排序
# -----------------------
# Gene Symbol 层的排序：按照 df_gene$id 排序
gene_to_id <- setNames(df_gene$id, df_gene$X3)  # 从 df_gene 获取 id
unique_M <- unique(df_cnt$M)  # 获取 M 层中的所有独特节点
M_with_id <- data.frame(M = unique_M) %>%
  mutate(id = gene_to_id[as.character(M)]) %>%
  filter(!is.na(id)) %>%  # 移除缺失 id 的节点
  #arrange(desc(id))  # 按照 id 排序
  arrange(id)  # 按照 id 排序
M_levels <- as.character(M_with_id$M)  # 获取排序后的 M_levels

# -----------------------
# 3.6) 其他层 (D 和 H) 排序 — D 层强制 Others 在最底部
# -----------------------

# 获取 D 层所有独特值
all_D_unique <- unique(df_cnt$D) %>% as.character()

# 构建 levels：先放 "Others"（作为第一个 → 最底部），然后放其他非-Others（保持它们原来的相对顺序）
non_others <- setdiff(all_D_unique, "Others")

D_levels <- c(
  if ("Others" %in% all_D_unique) "Others" else character(0),   # 先放 Others → 底部
  non_others                                                # 然后其他，按原来顺序
)

# H 和 M 保持不变
H_levels <- unique(df_cnt$H)
M_levels <- as.character(M_with_id$M)

# 应用 factor
df_cnt <- df_cnt %>%
  mutate(
    D = factor(D, levels = D_levels),
    H = factor(H, levels = H_levels),
    M = factor(M, levels = M_levels)
  )

# 调试输出：确认 Others 是 levels 的第一个
print("D layer levels (first should be Others for bottom position):")
print(levels(df_cnt$D))

# -----------------------
# 4) 分段构建 Sankey 数据
# -----------------------
# --- 4.1 Phylum -> Pathway
tab_DH <- df_cnt %>% 
  group_by(D, H) %>% 
  summarise(counts = sum(counts), .groups = "drop") %>% 
  mutate(edge_id = row_number())
df1 <- bind_rows(
  tab_DH %>% transmute(stage = "Phylum (Others)", node = D, counts, edge_id, connector = "from"),
  tab_DH %>% transmute(stage = "Pathway", node = H, counts, edge_id, connector = "to")
) %>% mutate(stage = factor(stage, levels = c("Phylum (Others)", "Pathway", "Gene Symbol")))

# --- 4.2 Pathway -> Gene
tab_HM <- df_cnt %>% 
  group_by(H, M) %>% 
  summarise(counts = sum(counts), .groups = "drop") %>% 
  mutate(edge_id = row_number() + max(tab_DH$edge_id))
df2_long <- bind_rows(
  tab_HM %>% transmute(stage = "Pathway", node = H, counts, edge_id, connector = "from"),
  tab_HM %>% transmute(stage = "Gene Symbol", node = M, counts, edge_id, connector = "to")
) %>% mutate(stage = factor(stage, levels = c("Phylum (Others)", "Pathway", "Gene Symbol")))

# -----------------------
# 5) 位置参数（保持 as_is）
# -----------------------
pos <- position_sankey(width = 0.08, order = "as_is", v_space = "auto")

# -----------------------配色
# 你给定的基准颜色
col_L1 <- "#A8A692"  # 浅灰色
col_L2 <- "#DECC99"  # 浅黄色
col_L3 <- "#728F8F"  # 浅蓝色

nodes_D <- df1 %>% filter(stage == "Phylum (Others)") %>% pull(node) %>% unique() %>% as.character()
nodes_H <- unique(c(
  df1 %>% filter(stage == "Pathway") %>% pull(node),
  df2_long %>% filter(stage == "Pathway") %>% pull(node)
)) %>% as.character()
nodes_M <- df2_long %>% filter(stage == "Gene Symbol") %>% pull(node) %>% unique() %>% as.character()

# 从“深色 → 浅色”（更深和更浅的渐变）
pal_D <- colorRampPalette(c("#7E7A64", col_L1, "#F0F3F0"))(length(nodes_D)) # 深灰色到浅灰色
pal_H <- colorRampPalette(c("#C5B07A", col_L2, "#F7F1D4"))(length(nodes_H)) # 深黄色到浅黄色
pal_M <- colorRampPalette(c("#5D6E6D", col_L3, "#E8F3F3"))(length(nodes_M)) # 深蓝色到浅蓝色

cols <- c(
  setNames(pal_D, nodes_D),
  setNames(pal_H, nodes_H),
  setNames(pal_M, nodes_M)
)
# 兜底，防止漏色
all_nodes <- unique(c(df1$node, df2_long$node)) %>% as.character()
miss <- setdiff(all_nodes, names(cols))
if (length(miss) > 0) {
  cols <- c(cols, setNames(rep("#BDBDBD", length(miss)), miss))
}

# -----------------------
# 7) 绘图 (调整列间距，使图更紧凑)
# -----------------------
p <- ggplot(
  data = df1,
  aes(x = stage, y = counts, group = node, edge_id = edge_id, connector = connector)
) +
  # Phylum -> Pathway
  geom_sankeynode(aes(fill = node), color = NA, linewidth = 0, position = pos) +
  geom_sankeyedge(aes(fill = node), position = pos, alpha = 0.75) +
  
  # Pathway -> Gene
  geom_sankeynode(data = df2_long, aes(fill = node), color = NA, linewidth = 0, position = pos) +
  geom_sankeyedge(data = df2_long, aes(fill = node), position = pos, alpha = 0.75) +
  
  # 标签：偏移量和字体大小保持你的设置
  geom_text(
    data = df1 %>% filter(connector == "from"),
    aes(label = node),
    stat = "sankeynode",
    position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.15),
    hjust = 0, size = 5
  ) +
  geom_text(
    data = df1 %>% filter(connector == "to"),
    aes(label = node),
    stat = "sankeynode",
    position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.08),
    hjust = 0, size = 4.2
  ) +
  geom_text(
    data = df2_long %>% filter(connector == "to"),
    aes(label = node),
    stat = "sankeynode",
    position = position_sankey(v_space = "auto", order = "as_is", nudge_x = 0.08),
    hjust = 0, size = 4, fontface = "italic"
  ) +
  
  # 标题
  ggtitle("HD Sankey: Sulfur Metabolism") +
  
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = cols) +

  scale_x_discrete(expand = expansion(mult = c(0.15, 0.15))) +
  
  # Y轴扩展：上下各留出 5% 的空白，避免图形顶天立地
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18, margin = margin(b = 0)),

    plot.margin = margin(t = 2, r = 3, b = 2, l = 3, unit = "cm"), 
    
    legend.position = "none",
    # 巧妙利用 X 轴文本作为底部标题
    axis.text.x = element_text(size = 18, face = "bold", margin = margin(t = 0)) 
  )

# -----------------------
# 8) 导出
# -----------------------
out_png <- file.path(dir_path, "Sankey_microbeTop15_Nitrogen Metabolism_4x3rev.png")
out_pdf <- file.path(dir_path, "Sankey_microbeTop15_Nitrogen Metabolism_4x3rev.pdf")
ggsave(out_png, p, width = 12, height = 9, dpi = 600) # 4:3比例
ggsave(out_pdf, p, width = 12, height = 9)
