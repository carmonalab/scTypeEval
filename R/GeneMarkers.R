# compute gene markers by:
# 1- Highly variable genes (HVG)
# 2- DEG between clusters (DEG)
# 3- Others...

# This will be added to slot gene.list of scTypeEval object
# Function to compute HVGs for a single matrix
compute_hvg <- function(mat,
                        ngenes = 500,
                        margin = 1L) {
   if (margin == 1L) {
      gene_mean <- Matrix::rowMeans(mat)
      gene_variance <- Matrix::rowSums((mat - gene_mean)^2) / (ncol(mat) - 1)
   } else if (margin == 2L) {
      gene_mean <- Matrix::colMeans(mat)
      gene_variance <- Matrix::colSums((mat - gene_mean)^2) / (nrow(mat) - 1)
   } else {
      stop("Invalid margin. Use 1 for rows or 2 for columns.")
   }
   
   # Coefficient of variation
   cv <- gene_variance / gene_mean
   cv[is.na(cv) | is.infinite(cv)] <- 0  # Handle edge cases
   
   # Rank genes by CV and select the top ngenes
   ranked_genes <- order(cv, decreasing = TRUE)[seq_len(min(ngenes, length(cv)))]
   if (margin == 1L) {
      hvg <- rownames(mat)[ranked_genes]
   } else {
      hvg <- colnames(mat)[ranked_genes]
   }
   return(hvg)
}

get_hvg <- function(norm_mat, 
                    sample = NULL,
                    ngenes = 500, 
                    margin = 1L,
                    bparam = BiocParallel::SerialParam()) {
   # If sample is NULL, compute HVGs for the entire matrix
   if (is.null(sample)) {
   top_hvgs <- compute_hvg(mat = norm_mat,
                              ngenes = ngenes,
                              margin = margin)
   } else {
      
      # If sample is not NULL, compute HVGs for each sample
      hvg_per_sample <- BiocParallel::bplapply(unique(sample),
                                               BPPARAM = bparam,
                                               function(s) {
                                                  sample_mat <- norm_mat[, sample == s, drop = FALSE]
                                                  compute_hvg(mat = sample_mat,
                                                              ngenes = ngenes * 2, # double ngenes to get final list desired
                                                              margin = margin)
                                               })
      
      # Create a table of all HVGs and their frequencies across samples
      all_hvgs <- unique(unlist(hvg_per_sample))
      
      # Calculate frequency of each HVG across samples
      freq_table <- table(unlist(hvg_per_sample))
      hvg_freq <- freq_table[all_hvgs]
      
      # Compute rank within each sample
      rank_matrix <- vapply(hvg_per_sample, function(hvg) {
         ranks <- match(all_hvgs, hvg)  # Rank within this sample
         ranks[is.na(ranks)] <- ngenes * 2     # Set non-present genes to max
         ranks
      }, FUN.VALUE = numeric(length(all_hvgs)))
      
      # Calculate median rank across samples for each gene
      med_rank <- apply(rank_matrix, 1, function(x) median(x, na.rm = TRUE))
      
      # Rank genes first by frequency, then by median rank
      rank_order <- order(-hvg_freq, med_rank)
      top_hvgs <- all_hvgs[rank_order][seq_len(min(ngenes, length(rank_order)))]

   }
   
   return(top_hvgs)

}


get_gene_var <- function(norm_mat,
                        sample = NULL,
                        ngenes = 500, 
                        equiweight = TRUE,
                        bparam = BiocParallel::SerialParam(),
                        ...){
   
   var <- scrapper::modelGeneVariances(x = norm_mat,
                                       block = sample,
                                       block.weight.policy = if(equiweight) "equal" else "variable",
                                       num.threads = BiocParallel::bpnworkers(bparam),
                                       ...)$statistics
   
   top <- scrapper::chooseHighlyVariableGenes(var$residuals,
                                              top = ngenes,
                                              keep.ties = FALSE)
   # most variable first
   top <- top[order(var$residuals[top], decreasing = TRUE)]
   
   return(rownames(var)[top])
   
}



# get markers using scrapper::scoreMarkers: genes with the largest log-fold
# change (delta.mean) against at least `min_prop` of the other cell types,
# and a positive Cohen's d at the same quantile
get_deg <- function(mat, # normalized gene expression matrix!,
                    ident,
                    block = NULL,
                    ngenes_celltype = 50,
                    ncores = 1,
                    bparam = NULL,
                    progressbar = TRUE,
                    min_prop = 0.6,
                    unlist = TRUE, # wheter to return a vector of genes (TRUE) or a list per ident (FALSE)
                    ...){
   
   param <- set_parallel_params(ncores = ncores,
                                bparam = bparam,
                                progressbar = progressbar)
   
   q <- round(1 - min_prop, 10)
   sc <- scrapper::scoreMarkers(x = mat,
                                groups = ident,
                                block = block,
                                compute.summary.quantiles = q,
                                num.threads = BiocParallel::bpnworkers(param),
                                ...)
   de <- scrapper::formatScoreMarkersResult(sc, rownames(mat))
   
   markers <- lapply(de,
                function(d){
                   lfc <- d[[grep("^delta\\.mean\\.quantile", colnames(d), value = TRUE)]]
                   cd <- d[[grep("^cohens\\.d\\.quantile", colnames(d), value = TRUE)]]
                   keep <- which(lfc > 0 & (is.na(cd) | cd > 0))
                   keep <- keep[order(lfc[keep], decreasing = TRUE)]
                   d <- d[head(keep, ngenes_celltype), , drop = FALSE]
                   
                   return(rownames(d))
                })
   if(unlist){
      markers <- markers |>
         unlist() |>
         unique()
   }

   return(markers)
   
}



