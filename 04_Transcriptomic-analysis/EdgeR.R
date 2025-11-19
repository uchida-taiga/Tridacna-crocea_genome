library(edgeR)

####################################
### 1. Load quantification files ###
####################################

files <- list.files(pattern = "_counts\\.txt$")
stopifnot(length(files) > 0)

# Load each file
read_fc <- function(f) {
  df <- read.delim(f, comment.char = "#", check.names = FALSE)
  meta_cols <- c("Geneid","Chr","Start","End","Strand","Length")
  cnt_col <- setdiff(colnames(df), meta_cols)
  stopifnot(length(cnt_col) == 1)
  data.frame(Geneid = df$Geneid,
             Length = df$Length,
             count  = as.integer(df[[cnt_col]]),
             stringsAsFactors = FALSE)
}
lst <- lapply(files, read_fc)

# Concatenate
common_ids <- Reduce(intersect, lapply(lst, function(x) x$Geneid))
stopifnot(length(common_ids) > 0)
length_vec <- lst[[1]][match(common_ids, lst[[1]]$Geneid), "Length"]
names(length_vec) <- common_ids

countmat <- sapply(seq_along(lst), function(i) {
  x <- lst[[i]]
  x$count[match(common_ids, x$Geneid)]
})
rownames(countmat) <- common_ids
colnames(countmat) <- sub("_counts\\.txt$", "", basename(files))

storage.mode(countmat) <- "integer"

dat <- countmat


###################################
### 2. Calculate CPM, TPM, RPKM ###
###################################

# Calculate normalization factors using TMM
y <- DGEList(counts=dat)
y <- calcNormFactors(y, method="TMM")

# Calculate CPM
cpm <- cpm(y)

# Calculate RPKM
### featureCounts の Length 列(bp)をそのまま使用 ###
len.ordered <- length_vec[rownames(y$counts)]  # bp 単位
rpkm <- rpkm(y, gene.length = len.ordered)

# Calculate TPM
tpm <- t(t(rpkm)/colSums(rpkm))*1e6

# Save to files
write.table(cpm, file="cpm.tmm-normalized.txt", sep="\t", quote=F)
write.table(rpkm, file="rpkm.tmm-normalized.txt", sep="\t", quote=F)
write.table(tpm, file="tpm.tmm-normalized.txt", sep="\t", quote=F)

                                       
#####################################
### 3. Comparison between tissues ###
#####################################

# Generate groups based on tissues
map_tissue <- function(s) {
  if (grepl("^adductor_muscle", s)) return("AM")
  if (grepl("^ctenidium", s)) return("GL")
  if (grepl("^digestive_diverticula", s)) return("HP")
  if (grepl("^kidney", s)) return("KN")
  if (grepl("^outer_mantle", s)) return("OM")
  if (grepl("^pedal_mantle", s)) return("PM")
  return(NA_character_)
}
group <- factor(vapply(colnames(dat), map_tissue, character(1)),
                levels = c("AM","GL","HP","KN","OM","PM"))
stopifnot(!any(is.na(group)))

d1 <- DGEList(counts=dat, group=group)

# Filter lowly expressed genes
keep <- filterByExpr(d1)
d1 <- d1[keep,, keep.lib.sizes=FALSE]

# Build the design matrix
design <- model.matrix(~0+group, data=d1$samples)
colnames(design) <- levels(d1$samples$group)
design

# Calculate normalization factors and estimate common, trended, and tagwise dispersions
d1 <- calcNormFactors(d1)
d1 <- estimateGLMCommonDisp(d1,design)
d1 <- estimateGLMTrendedDisp(d1, design)
d1 <- estimateGLMTagwiseDisp(d1, design)

# Run quasi-likelihood F-tests with a GLM
fit <- glmQLFit(d1,design)
GLvsAM <- glmQLFTest(fit, contrast=c(-1,1,0,0,0,0))

# Save to file
tmp1 <- topTags(GLvsAM, adjust.method="BH", n=nrow(d1$counts))
write.table(tmp1$table, "GLvsAM.txt", sep="\t", quote=F)
