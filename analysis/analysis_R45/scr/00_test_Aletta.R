seurat_obj <- readRDS("../../out/object/analysis_R45/28_Azimuth_lymphocytes_sct20.rds")


# no need as it is alredy in the object -----------------------------------
# 
# query@reductions$ref.umap@cell.embeddings %>%
#   data.frame() %>%
#   rownames_to_column("barcode")
# umap_df <- read.delim("../../out/table/analysis_R45/28_lymphocytes_sct20_CoordUMAP_Azimuth_HumanPBMCRef_celltype.l2.tsv")
# 
# head(umap_df)
# head(colnames(seurat_obj))
# head(umap_df$barcode)
# 
# umap_df <- umap_df %>%
#   filter(barcode %in% colnames(seurat_obj))
# 
# umap_df <- umap_df[match(colnames(seurat_obj), umap_df$barcode), ]
# stopifnot(all(umap_df$barcode == colnames(seurat_obj)))
# 
# umap_mat <- as.matrix(umap_df[, c("UMAP_1", "UMAP_2")])
# rownames(umap_mat) <- umap_df$barcode
# colnames(umap_mat) <- c("UMAP_1", "UMAP_2")
# 
# seurat_obj[["umap_azimuth"]] <- CreateDimReducObject(
#   embeddings = umap_mat,
#   key = "AZIMUTH_UMAP_",
#   assay = DefaultAssay(seurat_obj)
# )
# -------------------------------------------------------------------------


# -------------------------------------------------------------------------
# I think is better to separate the motification and assignament
# seurat_obj@meta.data <- seurat_obj@meta.data %>%
#   mutate(
#     predicted.custom = case_when(
#       predicted.celltype.l2 == "Plasmablast" ~ predicted.celltype.l2,
#       TRUE ~ predicted.celltype.l1
#     )
#   )

# make custom socres and predictions following Aletta's reccomendation
meta_test <- seurat_obj@meta.data %>%
  mutate(predicted.custom = case_when(predicted.celltype.l2 == "Plasmablast"~predicted.celltype.l2,
                                      T ~ predicted.celltype.l1),
         predicted.custom.score = case_when(predicted.celltype.l2 == "Plasmablast"~predicted.celltype.l2.score,
                                            T ~ predicted.celltype.l1.score))

# swap the meta
seurat_obj@meta.data <- meta_test


DimPlot(
  seurat_obj,
  reduction = "ref.umap",
  group.by = "predicted.custom",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Azimuth UMAP colored by predicted.custom")


# I would probably split the data
class <- "custom"
class_label <- paste0("predicted.",class)

# Construct the exact column names dynamically
col_class <- paste0("predicted.", class)
col_class_score <- paste0("predicted.", class, ".score")
cluster_query <- "SCT_snn_res.0.5"
var_split <- "region"


meta_query <- seurat_obj@meta.data %>%
  mutate(
    robust_class = case_when(.data[[col_class_score]] > 0.75 & mapping.score > 0.75 ~ .data[[col_class]],
                             TRUE ~ "uncertain"),
    predicted.class = .data[[col_class]],
    predicted.class.score = .data[[col_class_score]],
    cluster.query = .data[[cluster_query]],
    var_split = .data[[var_split]]) %>%
  rownames_to_column("barcode")

UMAP_ref <- seurat_obj@reductions$ref.umap@cell.embeddings %>% 
  data.frame() %>% 
  rownames_to_column("barcode")

data_query <- left_join(UMAP_ref,meta_query,"barcode")

# divide the dataset into uncertain and not
data_query_unc <- data_query %>%
  filter(robust_class == "uncertain")
#
data_query_defined <- data_query %>%
  filter(robust_class != "uncertain")

# average the position of the clusters
data_query_avg <- data_query_defined %>% group_by(robust_class) %>% select(UMAP_1, UMAP_2) %>% summarize_all(mean)

colors_manual <- c(
  "CD4 T" = "red",
  "CD8 T" = "blue",
  "B" = "magenta",
  "Plasmablast" = "purple",
  "other T" = "pink",
  "other" = "cyan"
)

# build the plot using both info
ggplot()+
  geom_point(data = data_query_unc,aes(x = UMAP_1,y = UMAP_2),size=0.3,alpha=0.1,col="gray") +
  geom_point(data = data_query_defined,aes(x = UMAP_1,y = UMAP_2, col = robust_class),size=0.3,alpha=0.8) +
  guides(colour = guide_legend(override.aes = list(size=5))) +
  # labs(color= "Clusters") +
  ggrepel::geom_text_repel(data = data_query_avg,aes(x = UMAP_1,y = UMAP_2,label = robust_class),col="black")+
  theme_cowplot() +
  scale_color_manual(values = colors_manual) +
  ggtitle("Azimuth UMAP colored by predicted.custom (low-confidence in grey)")


# -------------------------------------------------------------------------

# # Let's make the low-confidence ones in grey by filtering
# seurat_obj@meta.data <- seurat_obj@meta.data %>%
#   mutate( predicted.custom = case_when
#           ( predicted.celltype.l2 == "Plasmablast" ~ predicted.celltype.l2,
#             TRUE ~ predicted.celltype.l1 ),
#           predicted.custom.score = case_when( predicted.celltype.l2 == "Plasmablast" ~ predicted.celltype.l2.score,
#                                               TRUE ~ predicted.celltype.l1.score ),
#           # NEW: column for plotting colors
#           plot_celltype = ifelse(predicted.custom.score >= 0.5, predicted.custom,
#                                  "Low confidence") )
# # Make factor so "Low confidence" is last (grey)
# 
# seurat_obj@meta.data$plot_celltype <- factor( seurat_obj@meta.data$plot_celltype, levels = c(setdiff(unique(seurat_obj@meta.data$plot_celltype), "Low confidence"), "Low confidence") )
# 
# # Custom colors for up to 10 cell types
# colors_manual <- c(
#   "CD4 T" = "red",
#   "CD8 T" = "blue",
#   "B" = "magenta",
#   "Plasmablast" = "purple",
#   "other T" = "pink",
#   "other" = "cyan"
# )
# 
# # Add grey for low-confidence
# colors_full <- c(colors_manual, "Low confidence" = "grey")
# 
# # Only keep colors for cell types that actually exist
# colors_full <- colors_full[names(colors_full) %in% unique(seurat_obj$plot_celltype)]
# 
# # Plot
# DimPlot(
#   seurat_obj,
#   reduction = "ref.umap",
#   group.by = "plot_celltype",
#   label = TRUE,
#   repel = TRUE,
#   cols = colors_full
# ) +
#   ggtitle("Azimuth UMAP colored by predicted.custom (low-confidence in grey)")
