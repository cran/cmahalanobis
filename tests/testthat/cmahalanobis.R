# cmahalanobis.R

#' @importFrom stats mahalanobis cov var as.formula dist as.dist hclust na.omit pchisq sd pnorm cor pt cov.wt as.dendrogram
#' @importFrom graphics identify par mtext
#' @importFrom matrixStats sum2 colMedians colSds rowSums2 colMeans2
#' 
#' @name cmahalanobis
#' @title Calculate the Mahalanobis distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Mahalanobis distances about each pair of factors inside them. You can also select "index" to calculate the Mahalanobis distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Mahalanobis distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore factors, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param pvalues_chisq If TRUE, print the result of the chi-squared test on squared distances. The distances with "pvalues_chisq = FALSE" are not squared; instead, with "pvalues_chisq = TRUE", the squared Mahalanobis distances with corresponding p_values will be printed. Default is FALSE.
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @param wcov vector of weights for each observation, used for covariance calculation. If NULL (default), weights will be equal.
#' @return According to the option chosen in formula and in pvalues_chisq, with "index" and "pvalues_chisq = TRUE" the squared Mahalanobis distance matrix will be printed with corresponding pvalues; instead, with "index" and "pvalues_chisq = FALSE", only the Mahalanobis distances (not squared) will be printed. By specifying variables, the Mahalanobis distances matrix or matrices (two or more) between each pair of factors and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "cmahalanobis(mtcars, ~am + carb + index)" will print distances and plot only considering "index". Optionally, rows with NA values are omitted. 
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' cmahalanobis(CO2, ~Plant, pvalues_chisq = TRUE, 
#'               plot = TRUE, 
#'               grouping_stat = 'SDS', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cmahalanobis(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#'    
#' @export
cmahalanobis <- function(dataset, formula, plot = TRUE, 
                         min_group_size = 3, method = "average", pvalues_chisq = TRUE, max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, wcov = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values removal on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else if (is.null(w)) {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    n <- nrow(data_for_dist)
    
    # General covariance for singular matrices
    if (is.null(wcov)) {
      cov_data_dist <- cov(data_for_dist)
    }
    else if (!is.null(wcov)) {
      cov_data_dist <- cov.wt(data_for_dist, wt = wcov)
    }
    cov_X <- cov_data_dist + diag(1e-6, ncol(data_for_dist))
    inv_cov <- solve(cov_X)
    
    L <- chol(inv_cov)
    Z <- data_for_dist %*% L
    
    # D^2 = sum(z_i^2) + sum(z_j^2) 
    sq_norm <- rowSums(Z^2)
    D2_mat <- outer(sq_norm, sq_norm, "+") - 2 * (Z %*% t(Z))
    
    D2_mat[D2_mat < 0] <- 0
    D_mat <- round(sqrt(D2_mat), digits = 7)
    
    D2 <- as.dist(D_mat)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cmahalanobis")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    res_list <- list(index = list(distances = D_mat))
    
    if (pvalues_chisq == TRUE) {
      p_values <- pchisq(D_mat^2, df = (ncol(dataset) - 1), lower.tail = FALSE)
      res_list$index$p_values <- round(p_values, digits = 7)
    }
    
    return(res_list)
  }    
  
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    
    p_values <- NULL
    
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      if (!is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wcov)
        })
      } else if (is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      epsilon <- 1e-6
      for (i in 1:n) {
        mean_i <- means[[i]]
        cov_i <- covariances[[i]] + diag(epsilon, length(mean_i))
        for (j in 1:n) {
          if (i != j) {
            mean_j <- means[[j]]
            cov_j <- covariances[[j]] + diag(epsilon, length(mean_j))
            dist_ij <- round(sqrt(mahalanobis(mean_j, center = mean_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(mean_i, center = mean_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      if (!is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wcov)
        })
      } else if (is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      epsilon <- 1e-6
      for (i in 1:n) {
        median_i <- medians[[i]]
        cov_i <- covariances[[i]] + diag(epsilon, length(median_i))
        for (j in 1:n) {
          if (i != j) {
            median_j <- medians[[j]]
            cov_j <- covariances[[j]] + diag(epsilon, length(median_j))
            dist_ij <- round(sqrt(mahalanobis(median_j, center = median_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(median_i, center = median_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      if (!is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wcov)
        })
      } else if (is.null(wcov)) {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      epsilon <- 1e-6
      for (i in 1:n) {
        sds_i <- sds[[i]]
        cov_i <- covariances[[i]] + diag(epsilon, length(sds_i))
        for (j in 1:n) {
          if (i != j) {
            sds_j <- sds[[j]]
            cov_j <- covariances[[j]] + diag(epsilon, length(sds_j))
            dist_ij <- round(sqrt(mahalanobis(sds_j, center = sds_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(sds_i, center = sds_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      if (!is.null(wcov)) { 
        weighted_covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wt = wcov)
        })
      } 
      else {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      epsilon <- 1e-6
      for (i in 1:n) {
        weighted_mean_i <- weighted_means[[i]]
        cov_i <- weighted_covariances[[i]] + diag(epsilon, length(sds_i))
        for (j in 1:n) {
          if (i != j) {
            weighted_mean_j <- weighted_means[[j]]
            cov_j <- weighted_covariances[[j]] + diag(epsilon, length(sds_j))
            dist_ij <- round(sqrt(mahalanobis(weighted_mean_j, center = weighted_mean_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(weighted_mean_i, center = weighted_mean_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      if (!is.null(wcov)) { 
        weighted_covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wt = wcov)
        })
      } 
      else {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      epsilon <- 1e-6
      for (i in 1:n) {
        weighted_sds_i <- weighted_sds[[i]]
        cov_i <- weighted_covariances[[i]] + diag(epsilon, length(sds_i))
        for (j in 1:n) {
          if (i != j) {
            weighted_sds_j <- weighted_sds[[j]]
            cov_j <- weighted_covariances[[j]] + diag(epsilon, length(sds_j))
            dist_ij <- round(sqrt(mahalanobis(weighted_sds_j, center = weighted_sds_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(weighted_sds_i, center = weighted_sds_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      if (!is.null(wcov)) { 
        weighted_covariances <-  lapply(valid_groups, function(dt_group) {
          cov.wt(as.matrix((dt_group[sapply(dt_group, is.numeric)])), wt = wcov)
        })
      } 
      else {
        covariances <-  lapply(valid_groups, function(dt_group) {
          cov(as.matrix((dt_group[sapply(dt_group, is.numeric)])))
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      epsilon <- 1e-6
      for (i in 1:n) {
        weighted_median_i <- weighted_medians[[i]]
        cov_i <- weighted_covariances[[i]] + diag(epsilon, length(sds_i))
        for (j in 1:n) {
          if (i != j) {
            weighted_median_j <- weighted_medians[[j]]
            cov_j <- weighted_covariances[[j]] + diag(epsilon, length(weighted_median_j))
            dist_ij <- round(sqrt(mahalanobis(weighted_median_j, center = weighted_median_i, cov = cov_i)), digits = 7)
            dist_ji <- round(sqrt(mahalanobis(weighted_median_i, center = weighted_median_j, cov = cov_j)), digits = 7)
            distances[i, j] <- (dist_ij + dist_ji) / 2
            distances[j,i] <- distances[i,j]
          }
        }
      }
      
      if (pvalues_chisq == TRUE) {
        d <- (distances)^2
        p_values <- pchisq(d, df = (ncol(dt) - 1), lower.tail = FALSE)
        result[[grouping_var]]$p_values <- p_values
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cmahalanobis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances, p_values = p_values)
  }
  return(result)
}

#' @name generate_report_cmahalanobis
#' @title Generate a Microsoft Word document about the Mahalanobis distances matrix or matrices and the p-values matrix or matrices.
#' @description
#'  This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Mahalanobis distances matrix or matrices (two or more) and the p-values matrix or matrices.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Mahalanobis distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param pvalues_chisq If TRUE, print the result of the chi-squared test on squared distances. The resulting distances with "pvalues_chisq = FALSE" are not squared; instead, with "pvalues_chisq = TRUE", the squared Mahalanobis distance matrix with corresponding p_values will be printed. Default is FALSE.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd..
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @param wcov vector of weights for each observation, used for covariance calculation.
#' @return A Microsoft Word document about the Mahalanobis distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#'  About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#'  
#' 
#' @examples
#' 
#' generate_report_cmahalanobis(CO2, ~Plant + Type,
#'    pvalues_chisq = TRUE,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_cmahalanobis(airquality, ~Ozone,
#'    pvalues_chisq = FALSE,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#'  
#' @export
generate_report_cmahalanobis <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, pvalues_chisq = FALSE, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL, wcov = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if (!("index" %in% grouping_vars)) {
    
    if (pvalues_chisq == FALSE) {
      cmahalanobis_results <- cmahalanobis(dataset, formula, plot = FALSE, 
                                           min_group_size = min_group_size, pvalues_chisq = FALSE, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
    } else if (pvalues_chisq == TRUE) {
      cmahalanobis_results <- cmahalanobis(dataset, formula, plot = FALSE, 
                                           min_group_size = min_group_size, pvalues_chisq = TRUE, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
    }
    
    distances <- cmahalanobis_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescmaha(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescmaha(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcmahalanobis_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cmahalanobis.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcmahalanobis.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcmahalanobis_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name pvaluescmaha
#' @title Calculate the p_values matrix or matrices (two or more) for each pair of factors inside variable or variables (two or more), using Mahalanobis distances as a base.
#' @description
#' Using the Mahalanobis distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Mahalanobis distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation" methods.
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @param wcov vector of weights for each observation, used for covariance calculation.
#' 
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluescmaha(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE, 
#'    )
#'    
#' pvaluescmaha(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescmaha <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'median', w = NULL, wcov = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Mahalanobis 
    mahalanobis_results <- cmahalanobis(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
    distances <- mahalanobis_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cmahalanobis(permuted_data,
                                         as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cmahalanobis(bootstrap_data,
                                          as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, wcov = wcov)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- mahalanobis_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name ceuclide
#' @title Calculate the Euclidean distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Euclidean distances about each pair of factors inside them. You can also select "index" to calculate the Euclidean distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Euclidean distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore factors, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Euclidean distance matrix will be printed; instead, by specifying variables, the Euclidean distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "ceuclide(mtcars, ~am + carb + index)" will print distances only considering "index". Optionally, rows with missing values are omitted.
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' ceuclide(CO2, ~Plant, 
#'               plot = TRUE, 
#'               grouping_stat = 'mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' ceuclide(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
ceuclide <- function(dataset, formula, plot = TRUE, 
                     min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    D2 <- dist(data_for_dist, method = 'euclidean')
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using ceuclide")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- sqrt(sum2((vec_i - vec_j)^2))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- sqrt(sum2((median_i - median_j))^2)  
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- sqrt(sum2((sds_i - sds_j))^2)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- sqrt(sum2((weighted_means_i - weighted_means_j))^2)  
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- sqrt(sum2((weighted_sds_i - weighted_sds_j))^2)  
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- sqrt(sum2((weighted_medians_i - weighted_medians_j))^2)  
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using ceuclide"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name generate_report_ceuclide
#' @title Generate a Microsoft Word document about the Euclidean distances matrix or matrices and the p-values matrix or matrices.
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Euclidean distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Euclidean distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore factors, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Euclidean distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_ceuclide(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_ceuclide(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_ceuclide <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    ceuclide_results <- ceuclide(dataset, formula, plot = FALSE, 
                                 min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- ceuclide_results
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluesceucl(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluesceucl(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportceuclide_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_ceuclide.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportceuclide.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportceuclide_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}


#' @name pvaluesceucl
#' @title Calculate the p_values matrix or matrices (two or more) for each pair of factors inside variable or variables (two or more), using Euclidean distances as a base.
#' @description
#' Using the Euclidean distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Euclidean distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation" methods.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluesceucl(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvaluesceucl(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluesceucl <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Euclide 
    euclidean_results <- ceuclide(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- euclidean_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- ceuclide(permuted_data,
                                     as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- ceuclide(bootstrap_data,
                                      as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- euclidean_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name cmanhattan
#' @title Calculate the Manhattan distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Manhattan distances about the factors inside them. You can also select "index" to calculate the Manhattan distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Manhattan distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Manhattan distances matrix will be printed; instead, by specifying variables, the Manhattan distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "cmanhattan(mtcars, ~am + carb + index)" will print the distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' cmanhattan(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cmanhattan(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
cmanhattan <- function(dataset, formula, plot = TRUE, 
                       min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    D2 <- dist(data_for_dist, method = 'manhattan')
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cmanhattan")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- sum2(abs(vec_i - vec_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- sum2(abs(median_i - median_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- sum2(abs(sds_i - sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- sum2(abs(weighted_means_i - weighted_means_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- sum2(abs(weighted_sds_i - weighted_sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- sum2(abs(weighted_medians_i - weighted_medians_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cmanhattan"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}

#' @name generate_report_cmanhattan
#' @title Generate a Microsoft Word document about the Manhattan distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Manhattan distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Manhattan distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Manhattan distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cmanhattan(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_cmanhattan(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_cmanhattan <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if (!("index" %in% grouping_vars)) {
    
    cmanhattan_results <- cmanhattan(dataset, formula, plot = FALSE, 
                                     min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- cmanhattan_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescmanh(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescmanh(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcmanhattan_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cmanhattan.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcmanhattan.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcmanhattan_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name pvaluescmanh
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Manhattan distances as a base.
#' @description
#' Using the Manhattan distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Manhattan distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluescmanh(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvaluescmanh(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescmanh <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'median', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Manhattan 
    manhattan_results <- cmanhattan(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- manhattan_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cmanhattan(permuted_data,
                                       as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cmanhattan(bootstrap_data,
                                        as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    # Calcolo finale p-values con le repliche effettivamente calcolate
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- manhattan_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:", paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}


#' @name cchebyshev
#' @title Calculate the Chebyshev distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Chebyshev distances about the factors inside them. You can also select "index" to calculate the Chebyshev distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Chebyshev distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' 
#' @return According to the option chosen in formula, with "index" the Chebyshev distances matrix will be printed; instead, by specifying variables, the Chebyshev distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "cchebyshev(mtcars, ~am + carb + index)" will print distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples 
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' cchebyshev(CO2, ~Plant, 
#'               plot = TRUE, 
#'               grouping_stat = 'mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cchebyshev(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
cchebyshev <- function(dataset, formula, plot = TRUE, 
                       min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    D <- round(dist(data_for_dist, method = 'maximum'), digits = 7)
    
    if (plot) {
      hc <- hclust(D, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cchebyshev")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- max(abs((vec_i - vec_j)))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- max(abs((median_i - median_j))) 
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- max(abs((sds_i - sds_j)))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- max(abs((weighted_means_i - weighted_means_j)))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- max(abs((weighted_sds_i - weighted_sds_j)))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- max(abs((weighted_medians_i - weighted_medians_j)))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cchebyshev"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}

#' @name generate_report_cchebyshev
#' @title Generate a Microsoft Word document about the Chebyshev distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Chebyshev distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Chebyshev distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Chebyshev distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cchebyshev(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_cchebyshev(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_cchebyshev <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if (!("index" %in% grouping_vars)) {
    
    cchebyshev_results <- cchebyshev(dataset, formula, plot = FALSE,
                                     min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- cchebyshev_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluesccheb(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluesccheb(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcchebyshev_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cchebyshev.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcchebyshev.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcchebyshev_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}


#' @name pvaluesccheb
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Chebyshev distances as a base.
#' @description
#' Using the Chebyshev distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Chebyshev distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluesccheb(CO2, ~Plant + Type,
#'      pvalue.method = "permutation",
#'      seed = 122,
#'      num_replicas = 50,
#'      grouping_stat = 'median', 
#'      automatic_encoding = TRUE)
#'      
#' pvaluesccheb(airquality, ~Ozone,
#'      pvalue.method = 'bootstrap',
#'      na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluesccheb <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Chebyshev
    chebyshev_results <- cchebyshev(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- chebyshev_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cchebyshev(permuted_data,
                                       as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cchebyshev(bootstrap_data,
                                        as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- chebyshev_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}


#' @name chamming
#' @title Calculate the Hamming distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Hamming distances about the factors inside them. You can also select "index" to calculate the Hamming distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Hamming distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with "median" and "centroid" agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors, or for index, is computed, default is 0 (integer number is considered).
#' @return According to the option chosen in formula, with "index" the Hamming distances matrix will be printed; instead, by specifying variables, the Hamming distances matrix or matrices (two or more) between each pair of factors and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "chamming(mtcars, ~am + carb + index)" will print the distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' chamming(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' chamming(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#'    
#' 
#' @export
chamming <- function(dataset, formula, plot = TRUE, 
                     min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
      data_for_dist <- round(data_for_dist, tol_in_differences)
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
      data_for_dist <- round(data_for_dist, tol_in_differences)
    }
    
    nrows <- nrow(data_for_dist)
    
    h_dist <- Vectorize(function(i, j) sum2(round(data_for_dist[i, ], tol_in_differences) != round(data_for_dist[j, ], tol_in_differences)))
    
    D <- outer(1:nrows, 1:nrows, h_dist)
    
    D2 <- as.dist(D)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using chamming")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- round(means[[j]], tol_in_differences)
          b <- round(means[[i]], tol_in_differences)
          hamming_dist <- sum2(b != a)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- round(medians[[j]], tol_in_differences)
          b <- round(medians[[i]], tol_in_differences)
          hamming_dist <- sum2(b != a)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- round(sds[[j]], tol_in_differences)
          b <- round(sds[[i]], tol_in_differences)
          hamming_dist <- sum2(b != a)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- round(weighted_means[[i]], tol_in_differences)
          weighted_means_j <- round(weighted_means[[j]], tol_in_differences)
          
          hamming_dist <- sum2(weighted_means_i != weighted_means_j)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
          
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- round(weighted_sds[[i]], tol_in_differences)
          weighted_sds_j <- round(weighted_sds[[j]], tol_in_differences)
          
          hamming_dist <- sum2(weighted_sds_i != weighted_sds_j)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
          
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- round(weighted_medians[[i]], tol_in_differences)
          weighted_medians_j <- round(weighted_medians[[j]], tol_in_differences)
          
          hamming_dist <- sum2(weighted_medians_i != weighted_medians_j)
          distances[i, j] <- hamming_dist 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using chamming"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvalueschamm
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Hamming distances as a base.
#' @description
#' Using the Hamming distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Hamming distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factor is computed, default is 0 (integer number is considered).
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvalueschamm(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#'    
#' pvalueschamm(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvalueschamm <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'median', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Hamming
    hamming_results <- chamming(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    distances <- hamming_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- chamming(permuted_data,
                                     as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- chamming(bootstrap_data,
                                      as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- hamming_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}


#' @name generate_report_chamming
#' @title Generate a Microsoft Word document about the Hamming distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Hamming distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Hamming distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors is computed, default is 0 (integer number is considered).
#' @return A Microsoft Word document about the Hamming distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_chamming(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_chamming(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_chamming <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    chamming_results <- chamming(dataset, formula, plot = FALSE, 
                                 min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    
    distances <- chamming_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvalueschamm(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvalueschamm(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportchamming_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_chamming.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportchamming.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportchamming_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name ccanberra
#' @title Calculate the Canberra distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Canberra distances about the factors inside them. You can also select "index" to calculate the Canberra distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Canberra distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median, weighted median, weighted mean, weighted sd and SDS (standard deviations).
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Canberra distances matrix will be printed; instead, by specifying variables, the Canberra distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "ccanberra(mtcars, ~am + carb + index)" will print distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' ccanberra(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' ccanberra(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#'    
#'  # Example with the iris dataset
#'  ccanberra(iris, ~Species, 
#'  plot = TRUE, 
#'  grouping_stat = 'Weighted mean', 
#'  automatic_encoding = TRUE,
#'  w = c(2.0,3.5,1.5,2.5))
#' 
#' @export
ccanberra <- function(dataset, formula, plot = TRUE, 
                      min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    D <- dist(data_for_dist, method = 'canberra')
    
    if (plot) {
      hc <- hclust(D, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using ccanberra")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans(num_cols)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- (sum2(abs(vec_i - vec_j))) / sum2(abs(vec_i) + abs(vec_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- (sum2(abs(median_i - median_j))) / sum2(abs(median_i) + abs(median_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- (sum2(abs(sds_i - sds_j))) / sum2(abs(sds_i) + abs(sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- (sum2(abs(weighted_means_i - weighted_means_j))) / sum2(abs(weighted_means_i) + abs(weighted_means_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- (sum2(abs(weighted_sds_i - weighted_sds_j))) / sum2(abs(weighted_sds_i) + abs(weighted_sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- (sum2(abs(weighted_medians_i - weighted_medians_j))) / sum2(abs(weighted_medians_i) + abs(weighted_medians_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using ccanberra"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}

#' @name pvaluesccanb
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Canberra distances as a base.
#' @description
#' Using the Canberra distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Canberra distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w A vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluesccanb(CO2, ~Plant + Type,
#'     pvalue.method = "permutation",
#'     seed = 122,
#'     num_replicas = 50,
#'     grouping_stat = 'median', 
#'     automatic_encoding = TRUE)
#' 
#' pvaluesccanb(airquality, ~Ozone,
#'     pvalue.method = 'bootstrap',
#'     na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluesccanb <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Canberra
    canberra_results <- ccanberra(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- canberra_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- ccanberra(permuted_data,
                                      as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- ccanberra(bootstrap_data,
                                       as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- canberra_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_ccanberra
#' @title Generate a Microsoft Word document about the Canberra distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Canberra distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Canberra distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Canberra distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_ccanberra(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'Weighted mean', 
#'    automatic_encoding = TRUE, w = c(0.2,0.8,0.5,0.5,1))
#' 
#' generate_report_ccanberra(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_ccanberra <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    ccanberra_results <- ccanberra(dataset, formula, plot = FALSE, 
                                   min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- ccanberra_results
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluesccanb(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluesccanb(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportccanberra_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_ccanberra.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportccanberra.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportccanberra_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name cminkowski
#' @title Calculate the Minkowski distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Minkowski distances about the factors inside them. You can also select "index" to calculate the Minkowski distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Minkowski distances matrix or matrices (two or more).
#' @param p Order of the Minkowski distance.
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Minkowski distances matrix will be printed; instead, by specifying variables, the Minkowski distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' When p < 1, the Minkowski distance is a "dissimilarity" measure. When p >= 1,
#' the triangle inequality property is satisfied and we say "Minkowski distance". If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "cminkowski(mtcars, ~am + carb + index)" will print distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' cminkowski(CO2, ~Plant, p = 4, 
#'               plot = TRUE, 
#'               grouping_stat = 'mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cminkowski(airquality, ~index, p = 3,
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
cminkowski <- function(dataset, formula, p = 3, plot = TRUE, 
                       min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    D2 <- dist(data_for_dist, method = 'minkowski', p = p)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cminkowski")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- sum2(abs(vec_i - vec_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- sum2(abs(median_i - median_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- sum2(abs(sds_i - sds_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- sum2(abs(weighted_means_i - weighted_means_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- sum2(abs(weighted_sds_i - weighted_sds_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- sum2(abs(weighted_medians_i - weighted_medians_j)^(p))^(1/p)
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cminkowski"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}

#' @name pvaluescmink
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Minkowski dissimilarities/distances as a base.
#' @description
#' Using the Minkowski dissimilarity/distance for the dissimilarities/distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Minkowski dissimilarities/distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param p Order of the Minkowski dissimilarities/distances. The default value is 3.
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix of p_values and, optionally, the plot.
#' 
#' @note
#' When p < 1, the Minkowski distance is a "dissimilarity" measure. When p >= 1,
#' the triangle inequality property is satisfied and we say "Minkowski distance". This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continue.
#' 
#' @examples
#' 
#' pvaluescmink(CO2, ~Plant + Type,
#'    pvalue.method = "permutation", 
#'    seed = 122,
#'    num_replicas = 50,
#'    p = 3,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#'  pvaluescmink(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    p = 3,
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescmink <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, p = 3, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'median', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Minkowski
    minkowski_results <- cminkowski(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, p = p, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- minkowski_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cminkowski(permuted_data,
                                       as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, p = p, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cminkowski(bootstrap_data,
                                        as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, p = p, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- minkowski_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}


#' @name generate_report_cminkowski
#' @title Generate a Microsoft Word document about the Minkowski dissimilarities/distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Minkowski dissimilarities/distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Minkowski dissimilarities/distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param p Order of the Minkowski dissimilarities/distances. The default value is 3.
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Minkowski dissimilarities/distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @details
#' When p < 1, the Minkowski distance is a "dissimilarity" measure. When p >= 1,
#' the triangle inequality property is satisfied and we say "Minkowski distance".
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cminkowski(CO2, ~Plant + Type,
#'    p = 3,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_cminkowski(airquality, ~Ozone,
#'    p = 4,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#'    
#' @export
generate_report_cminkowski <- function(dataset, formula, p = 3, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    cminkowski_results <- cminkowski(dataset, formula, p = p, plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- cminkowski_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescmink(dataset, formula, p = p, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescmink(dataset, formula, p = p, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcminkowski_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cminkowski.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcminkowski.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcminkowski_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name ccosine
#' @title Calculate the Cosine dissimilarities for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Cosine dissimilarity about the factors inside them. You can also select "index" to calculate the Cosine distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Cosine dissimilarity matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Cosine dissimilarity matrix will be printed; instead, by specifying variables, the Cosine dissimilarities matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "ccosine(mtcars, ~am + carb + index)" will print distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' ccosine(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' ccosine(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#'    
#' @export
ccosine <- function(dataset, formula, plot = TRUE, 
                    min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    row_norms <- sqrt(rowSums(data_for_dist^2))
    
    data_norm <- data_for_dist / row_norms
    
    similarity_matrix <- tcrossprod(data_norm)
    
    D <- round(1 - similarity_matrix, digits = 7)
    D2 <- as.dist(D)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using ccosine")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <-  1 - (crossprod(vec_i, vec_j) / sqrt( crossprod(vec_i)*crossprod(vec_j) ))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- 1 - (crossprod(median_i, median_j) / sqrt( crossprod(median_i)*crossprod(median_j) ))  
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- 1- (crossprod(sds_i, sds_j) / sqrt( crossprod(sds_i)*crossprod(sds_j) ))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- 1- (crossprod(weighted_means_i, weighted_means_j) / sqrt( crossprod(weighted_means_i)*crossprod(weighted_means_j) ))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          dissimilarity <- 1- (crossprod(weighted_sds_i, weighted_sds_j) / sqrt( crossprod(weighted_sds_i)*crossprod(weighted_sds_j) ))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          dissimilarity <- 1- (crossprod(weighted_medians_i, weighted_medians_j) / sqrt( crossprod(weighted_medians_i)*crossprod(weighted_medians_j) ))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using ccosine"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvaluesccosi
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Cosine dissimilarities as a base.
#' @description
#' Using the Cosine distance, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Cosine distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size  Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutation or bootstrap replicas to employ, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.  
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' @examples
#' 
#' pvaluesccosi(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvaluesccosi(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluesccosi <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Cosine
    cosine_results <- ccosine(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- cosine_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- ccosine(permuted_data,
                                    as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- ccosine(bootstrap_data,
                                     as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- cosine_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_ccosine
#' @title Generate a Microsoft Word document about the Cosine dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Cosine distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Cosine distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Cosine distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' generate_report_ccosine(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'Weighted median', 
#'    automatic_encoding = TRUE, 
#'    w = c(0.2,0.8,0.5,0.5,1))
#' 
#' generate_report_ccosine(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_ccosine <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    ccosine_results <- ccosine(dataset, formula, plot = FALSE, 
                               min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- ccosine_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluesccosi(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluesccosi(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportccosine_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_ccosine.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportccosine.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportccosine_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name cbhattacharyya
#' @title Calculate the Bhattacharyya dissimilarities for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Bhattacharyya dissimilarities about the factors inside them. You can also select "index" to calculate the Bhattacharyya dissimilarities between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Bhattacharyya dissimilarities matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Bhattacharyya dissimilarities matrix will be printed; instead, by specifying variables, the Bhattacharyya dissimilarities matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' @note
#' If "index" is selected with variables, only dissimilarities between rows are calculated. Therefore, this snippet: "cbhattacharyya(mtcars, ~am + carb + index)" will print dissimilarities only considering "index". Optionally, rows with NA values can be omitted and negative values are transformed in 0.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' cbhattacharyya(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example beta and norm r.v.
#' 
#' set.seed(111)
#' a <- rnorm(50, mean = 3, sd = 3)
#' b <- rbeta(50, shape1 = 2, shape2 = 4)
#' mdat <- matrix(data = c(a,b), nrow = 2)
#' cbhattacharyya(data.frame(mdat), ~index, 
#'             plot = FALSE)
#' 
#' @export
cbhattacharyya <- function(dataset, formula, plot = TRUE, 
                           min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  # Handling negative values, transform them in 0
  numerical_idx <- sapply(dataset, is.numeric)
  dataset[numerical_idx] <- lapply(dataset[numerical_idx], function(x) ifelse(x < 0, 0, x))
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
      
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
      
    }
    
    # Normalize each row to sum to 1
    row_sums <- rowSums2(data_for_dist, na.rm = TRUE)
    # Avoid division by zero if a row is completely zero
    row_sums[row_sums == 0] <- 1
    distributions <- data_for_dist / row_sums
    
    S <- sqrt(distributions)
    D <- -log(S %*% t(S))
    D <- round(D, digits = 7)
    
    D2 <- as.dist(D)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cbhattacharyya")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e){
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings((paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping.")))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        m <- colMeans2(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          mean_i <- means[[i]]
          mean_j <- means[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(mean_i * mean_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        m <- colMedians(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(median_i * median_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        
        m <- colSds(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      # Calculate Bhattacharyya dissimilarity between each pair of groups.
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(sds_i * sds_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_mean_i <- weighted_means[[i]]
          weighted_mean_j <- weighted_means[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(weighted_mean_i * weighted_mean_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sd_i <- weighted_sds[[i]]
          weighted_sd_j <- weighted_sds[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(weighted_sd_i * weighted_sd_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
        
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_median_i <- weighted_medians[[i]]
          weighted_median_j <- weighted_medians[[j]]
          
          bhattacharyya_coeff <- sum2((sqrt(weighted_median_i * weighted_median_j)))
          bhattacharyya_dist <- -log(bhattacharyya_coeff)
          
          distances[i, j] <- round(bhattacharyya_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cbhattacharyya"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}



#' @name pvaluescbatt
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Bhattacharyya dissimilarities as a base.
#' @description
#' Using the Bhattacharyya dissimilarity for the dissimilarities calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument. 
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate Bhattacharyya dissimilarities matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluescbatt(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'Weighted median', 
#'    automatic_encoding = TRUE,
#'    w = c(0.2,0.8,0.5,0.5,1))
#' 
#' pvaluescbatt(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE,
#'    grouping_stat = 'mean', num_replicas = 50)
#' 
#' @export
pvaluescbatt <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Bhattacharyya
    bhattacharyya_results <- cbhattacharyya(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- bhattacharyya_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cbhattacharyya(permuted_data,
                                           as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cbhattacharyya(bootstrap_data,
                                            as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- bhattacharyya_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_cbhattacharyya
#' @title Generate a Microsoft Word document about the Bhattacharyya dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Bhattacharyya dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Bhattacharyya dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size  Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Bhattacharyya dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cbhattacharyya(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'Weighted median', 
#'    automatic_encoding = TRUE, 
#'    w = c(0.2,0.8,0.5,0.5,1))
#'    
#' generate_report_cbhattacharyya(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_cbhattacharyya <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    bhattacharyya_results <- cbhattacharyya(dataset, formula, plot = FALSE, 
                                            min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- bhattacharyya_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescbatt(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat= grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescbatt(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat= grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcbhattacharyya_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cbhattacharyya.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcbhattacharyya.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportccbhattacharyya_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name cjaccard
#' @title Calculate the Jaccard distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Jaccard distance about the factors inside them. You can also select "index" to calculate the Jaccard distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Jaccard distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating distances between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the distance for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors, or for index, is computed, default is 0 (integer number is considered).
#' @return According to the option chosen in formula, with "index" the Jaccard distances matrix will be printed; instead, by specifying variables, the Jaccard distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only dissimilarities between rows are calculated. Therefore, this snippet: "cjaccard(mtcars, ~am + carb + index)" will print dissimilarities only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' cjaccard(CO2, ~Plant, 
#'               plot = TRUE, 
#'               grouping_stat = 'Weighted mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE,
#'               w = c(1,5,3,4,2))
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cjaccard(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40,
#'    method = 'centroid')
#' 
#' @export
cjaccard <- function(dataset, formula, plot = TRUE, 
                     min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
      data_for_dist <- round(data_for_dist, tol_in_differences)
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
      data_for_dist <- round(data_for_dist, tol_in_differences)
    }
    
    distances <- matrix(0, nrow = nrow(data_for_dist), ncol = nrow(data_for_dist))
    
    for (i in (1:(nrow(data_for_dist) - 1))) {
      for (j in ((i + 1):nrow(data_for_dist))) {
        a <- pmax(round(data_for_dist[i, ], tol_in_differences), 0)
        b <- pmax(round(data_for_dist[j, ], tol_in_differences), 0)
        
        intersection_val <- sum2(pmin(a, b))
        union_val <- sum2(pmax(a, b))
        
        jaccard_similarity <- intersection_val / union_val
        
        jaccard_dist <- 1 - jaccard_similarity 
        distances[i, j] <- round(jaccard_dist, digits = 7)
        distances[j, i] <- distances[i, j]
      }
    }
    
    D2 <- as.dist(distances)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cjaccard")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- pmax(round(means[[i]], tol_in_differences), 0)
          b <- pmax(round(means[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- pmax(round(medians[[i]], tol_in_differences), 0)
          b <- pmax(round(medians[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- pmax(round(sds[[i]], tol_in_differences), 0)
          b <- pmax(round(sds[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          a <- pmax(round(weighted_means[[i]], tol_in_differences), 0)
          b <- pmax(round(weighted_means[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          a <- pmax(round(weighted_sds[[i]], tol_in_differences), 0)
          b <- pmax(round(weighted_sds[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          a <- pmax(round(weighted_medians[[i]], tol_in_differences), 0)
          b <- pmax(round(weighted_medians[[j]], tol_in_differences), 0)
          
          intersection_val <- sum2(pmin(a, b))
          union_val <- sum2(pmax(a, b))
          
          jaccard_similarity <- intersection_val / union_val
          
          jaccard_dist <- 1 - jaccard_similarity 
          distances[i, j] <- round(jaccard_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cjaccard"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvaluescjacc
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Jaccard distances as a base.
#' @description
#' Using the Jaccard distance for the distance calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Jaccard distance matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors is computed, default is 0 (integer number is considered).
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues
#' 
#' @examples
#' 
#' pvaluescjacc(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvaluescjacc(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescjacc <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Jaccard
    jaccard_results <- cjaccard(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    distances <- jaccard_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cjaccard(permuted_data,
                                     as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cjaccard(bootstrap_data,
                                      as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- jaccard_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_cjaccard
#' @title Generate a Microsoft Word document about the Jaccard distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor and returns a Microsoft Word document about the Jaccard distances matrix or matrices and the p-values matrix or matrices.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Jaccard distances matrix or matrices and the p_values matrix or matrices.
#' @param pvalue.method A p_value method used to calculate the matrix, the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors is computed, default is 0 (integer number is considered).
#' @return A Microsoft Word document about the Jaccard distance matrix or matrices and the p_values matrix or matrices.
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cjaccard(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_cjaccard(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_cjaccard <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    jaccard_results <- cjaccard(dataset, formula, plot = FALSE, 
                                min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    
    distances <- jaccard_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescjacc(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescjacc(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcjaccard_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cjaccard.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcjaccard.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcjaccard_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name chellinger
#' @title Calculate the Hellinger distances for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Hellinger distances about the factors inside them. You can also select "index" to calculate the Hellinger distances between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Hellinger distances matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the distance for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Hellinger distances matrix will be printed; instead, by specifying variables, the Hellinger distances matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only distances between rows are calculated. Therefore, this snippet: "chellinger(mtcars, ~am + carb + index)" will print the distances only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' chellinger(CO2, ~Plant, 
#'               plot = TRUE, 
#'               grouping_stat = 'mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with simulated data
#' 
#' a <- rnorm(50, mean = 3, sd = 3)
#' b <- rbeta(50, shape1 = 2, shape2 = 4)
#' c <- rbinom(50, size = 4, prob = 0.5)
#' 
#' mdat <- matrix(data = c(a,b,c), nrow = 3, dimnames = list(c("Gaussian", "Beta", "Binomial")))
#' 
#' chellinger(data.frame(mdat), ~index, 
#'         plot = TRUE)
#' 
#' @export
chellinger <- function(dataset, formula, plot = TRUE, 
                       min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  # Handling negative values, transform them in 0
  numerical_idx <- sapply(dataset, is.numeric)
  dataset[numerical_idx] <- lapply(dataset[numerical_idx], function(x) ifelse(x < 0, 0, x))
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
      
    }
    
    row_sums <- rowSums(data_for_dist, na.rm = TRUE)
    
    row_sums[row_sums == 0] <- 1
    distributions <- data_for_dist / row_sums
    
    sqrt_dist <- sqrt(distributions)
    
    bhattacharyya <- sqrt_dist %*% t(sqrt_dist)
    
    bhattacharyya[bhattacharyya > 1] = 1
    bhattacharyya[bhattacharyya < 0] = 0
    
    D <- round(sqrt(1 - bhattacharyya), digits = 7)
    
    D2 <- as.dist(D)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using chellinger")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        m <- colMeans2(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- means[[i]]
          b <- means[[j]]
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(a) - sqrt(b))^2))
          distances[i, j] <- round(hellinger_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        m <- colMedians(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- medians[[i]]
          b <- medians[[j]]
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(a) - sqrt(b))^2))
          distances[i, j] <- round(hellinger_dist, digits = 7) 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        m <- colSds(as.matrix(num_cols))
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:(n - 1)) {
        for (j in (i + 1):n) {
          a <- sds[[i]]
          b <- sds[[j]]
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(a) - sqrt(b))^2))
          distances[i, j] <- round(hellinger_dist, digits = 7) 
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
        
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(weighted_means_i) - sqrt(weighted_means_j))^2))
          distances[i, j] <- round(hellinger_dist, digits = 7) 
          distances[j, i] <- distances[i, j]
          
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- weighted_sds[[i]]
          weighted_sds_j <- weighted_sds[[j]]
          
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(weighted_sds_i) - sqrt(weighted_sds_j))^2))
          
          distances[i, j] <- round(hellinger_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
        
        s <- sum2(m, na.rm = TRUE)
        if (s == 0) {
          return(m)
        } else {
          return(m / s)
        }
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- weighted_medians[[i]]
          weighted_medians_j <- weighted_medians[[j]]
          
          hellinger_dist <- (1 / sqrt(2)) * sqrt(sum2((sqrt(weighted_medians_i) - sqrt(weighted_medians_j))^2))
          
          distances[i, j] <- round(hellinger_dist, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using chellinger"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvalueschell
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Hellinger distances as a base.
#' @description
#' Using the Hellinger distance for the distances calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Hellinger distances matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for 'bootstrap' and 'permutation'.
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvalueschell(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvalueschell(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvalueschell <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Hellinger
    hellinger_results <- chellinger(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- hellinger_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- chellinger(permuted_data,
                                       as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- chellinger(bootstrap_data,
                                        as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- hellinger_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}


#' @name generate_report_chellinger
#' @title Generate a Microsoft Word document about the Hellinger distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Hellinger distances matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Hellinger distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for 'bootstrap' and 'permutation'.
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Hellinger distances matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#'  generate_report_chellinger(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'  
#'  generate_report_chellinger(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_chellinger <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    hellinger_results <- chellinger(dataset, formula, plot = FALSE, 
                                    min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- hellinger_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvalueschell(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvalueschell(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportchellinger_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_chellinger.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportchellinger.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportchellinger_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name cbraycurtis
#' @title Calculate the Bray-Curtis dissimilarities for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Bray-Curtis dissimilarities about the factors inside them. You can also select "index" to calculate the Bray-Curtis dissimilarities between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Bray-Curtis dissimilarities matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @return According to the option chosen in formula, with "index" the Bray-Curtis dissimilarities matrix will be printed; instead, by specifying variables, the Bray-Curtis dissimilarities matrix or matrices (two or more) between each pair of factors and, optionally, the plot or plots (two or more) will be printed.
#' @note
#' If "index" is selected with variables, only dissimilarities between rows are calculated. Therefore, this snippet: "cbraycurtis(mtcars, ~am + carb + index)" will print dissimilarities only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' 
#' # Example with the CO2 dataset
#'
#' table(CO2$Plant)
#'
#' cbraycurtis(CO2, ~Plant, 
#'               plot = TRUE, 
#'               grouping_stat = 'mean', 
#'               na_removal = TRUE, 
#'               automatic_encoding = TRUE)
#' 
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cbraycurtis(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
cbraycurtis <- function(dataset, formula, plot = TRUE, 
                        min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    data_for_dist <- as.matrix(dataset_imputed[, predictors])
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
    }
    
    
    num <- as.matrix(dist(data_for_dist, method = 'manhattan'))
    r_sums <- rowSums(data_for_dist)
    den <- outer(r_sums, r_sums, FUN = '+')
    
    D <- (num / den)
    
    D <- round(D, digits = 7)
    D2 <- as.dist(D)
    
    if (plot) {
      hc <- hclust(D2, method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using cbraycurtis")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(D2, method = method))
    }
    
    return(list(index = list(distances = as.matrix(D))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings((paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping.")))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in i:n) {
          if (i == j) next
          
          vec_i <- means[[i]]
          vec_j <- means[[j]]
          
          dissimilarity <- (sum2(abs(vec_i - vec_j))) / sum2(abs(vec_i + vec_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          median_i <- medians[[i]]
          median_j <- medians[[j]]
          
          dissimilarity <- (sum2(abs(median_i - median_j))) / sum2(abs(median_i + median_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          sds_i <- sds[[i]]
          sds_j <- sds[[j]]
          
          dissimilarity <- (sum2(abs(sds_i - sds_j))) / sum2(abs(sds_i + sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- weighted_means[[i]]
          weighted_means_j <- weighted_means[[j]]
          
          dissimilarity <- (sum2(abs(weighted_means_i - weighted_means_j))) / sum2(abs(weighted_means_i + weighted_means_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          sds_i <- weighted_sds[[i]]
          sds_j <- weighted_sds[[j]]
          
          dissimilarity <- (sum2(abs(sds_i - sds_j))) / sum2(abs(sds_i + sds_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_median_i <- weighted_medians[[i]]
          weighted_median_j <- weighted_medians[[j]]
          
          dissimilarity <- (sum2(abs(weighted_median_i - weighted_median_j))) / sum2(abs(weighted_median_i + weighted_median_j))
          
          distances[i, j] <- round(dissimilarity, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using cbraycurtis"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvaluescbrcu
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Bray-Curtis dissimilarity as a base.
#' @description
#' Using the Bray-Curtis dissimilarity for the dissimilarities calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Bray-Curtis dissimilarities matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for 'bootstrap' or 'permutation'.
#' @param min_group_size Minimum group size to maintain. The default value is 3,therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor.  Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluescbrcu(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' pvaluescbrcu(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescbrcu <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Bray-Curtis
    braycurtis_results <- cbraycurtis(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    distances <- braycurtis_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- cbraycurtis(permuted_data,
                                        as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- cbraycurtis(bootstrap_data,
                                         as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- braycurtis_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_cbraycurtis
#' @title Generate a Microsoft Word document about the Bray-Curtis dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Bray-Curtis dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Bray-Curtis dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for 'bootstrap' or 'permutation'.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @return A Microsoft Word document about the Bray-Curtis dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_cbraycurtis(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'Weighted median', 
#'    automatic_encoding = TRUE, 
#'    w = c(0.2,0.8,0.5,0.5,1))
#' 
#' generate_report_cbraycurtis(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_cbraycurtis <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  
  if (!("index" %in% grouping_vars)) {
    
    braycurtis_results <- cbraycurtis(dataset, formula, plot = FALSE, 
                                      min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    
    distances <- braycurtis_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescbrcu(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescbrcu(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcbraycurtis_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_cbraycurtis.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcbraycurtis.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcbraycurtis_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name csorensendice
#' @title Calculate the Sorensen-Dice dissimilarities for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Sorensen-Dice dissimilarities about the factors inside them. You can also select "index" to calculate the Sorensen-Dice dissimilarities between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Sorensen-Dice dissimilarities matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the dissimilarity for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor.  Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median", "Weighted sd" or "index" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors, or for index, is computed, default is 0 (integer number is considered).
#' @return According to the option chosen in formula, with "index" the Sorensen-Dice dissimilarities matrix will be printed; instead, by specifying variables, the Sorensen-Dice dissimilarities matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' 
#' @note
#' If "index" is selected with variables, only dissimilarities between rows are calculated. Therefore, this snippet: "csorensendice(mtcars, ~am + carb + index)" will print dissimilarities only considering "index". Optionally, rows with NA values are omitted.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' csorensendice(CO2, ~Plant, 
#'    plot = TRUE, 
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' res <- csorensendice(airquality, ~index, 
#'    plot = TRUE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40)
#' 
#' @export
csorensendice <- function(dataset, formula, plot = TRUE, 
                          min_group_size = 3, method = "average", max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset))
    stop("The input must be a data frame.")
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0)
    stop("At least one grouping variable must be specified in the formula.")
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars))
    stop("Some grouping variables are not present in the dataset.")
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (("index" %in% grouping_vars) && !missing(grouping_stat)) {
    message("grouping_stat is only available with factors.")
  }
  
  if (grouping_stat != 'median' && grouping_stat != 'mean' && grouping_stat != 'SDS' && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("grouping_stat must be 'median', 'Weighted mean', ''Weighted sd', 'Weighted median', 'mean' or 'SDS'")
  }
  
  if (!is.null(w) && grouping_stat != 'Weighted mean' && grouping_stat != 'Weighted sd' && grouping_stat != 'Weighted median') {
    stop("Weights only possible with weighted statistics.")
  }
  
  if (automatic_encoding == TRUE) {
    encode_cols <- setdiff(names(dataset), grouping_vars)
    factor_cols <- encode_cols[sapply(dataset[encode_cols], is.factor)]
    char_cols   <- encode_cols[sapply(dataset[encode_cols], is.character)]
    int_cols    <- encode_cols[sapply(dataset[encode_cols], is.integer)]
    date_cols   <- encode_cols[sapply(dataset[encode_cols], function(x) inherits(x, "Date"))]
    dataset[factor_cols] <- lapply(dataset[factor_cols], function(x) as.numeric(as.factor(x)))
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specified "~index", use the individual mode.
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index"
    # Perform missing values remotion on rows
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " observations is performed.")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # In this case, grouping is performed for each row (i.e., each observation is its own group).
    # Predictors are all variables except for "index".
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    predictors <- setdiff(names(dataset_imputed)[numeric_cols], "index")
    data_for_dist <- as.matrix(dataset_imputed[, predictors])
    
    if (!is.null(w)) {
      vect <- w / sum(w)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, predictors]), 2, vect, "*")
      data_for_dist <- round(data_for_dist, tol_in_differences)
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, predictors])
      data_for_dist <- round(data_for_dist, tol_in_differences)
    }
    
    num <- as.matrix(dist(data_for_dist, method = 'manhattan'))
    r_sums <- rowSums(data_for_dist)
    den <- outer(r_sums, r_sums, FUN = '+')
    
    D2 <- (num / den)
    
    if (plot) {
      hc <- hclust(as.dist(D2), method = method)
      plot(as.dendrogram(hc), main = "Cluster Dendrogram on index using csorensendice")
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hclust(as.dist(D2), method = method))
    }
    
    return(list(index = list(distances = as.matrix(D2))))
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    groups <- split(dt, dt[[grouping_var]])
    group_sizes <-  sapply(groups, nrow)
    valid_groups <- groups[group_sizes >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable:", grouping_var, "- skipping."))
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == 'mean') {
      
      means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMeans2(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      # Calculate Sorensen-Dice dissimilarity between each pair of groups.
      for (i in 1:n) {
        for (j in 1:n) {
          specie_1 <- round(means[[i]], tol_in_differences)
          specie_2 <- round(means[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(specie_1, specie_2))) / (sum2(specie_1) + sum2(specie_2))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on mean values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'median') {
      
      medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colMedians(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      # Calculate Sorensen-Dice dissimilarity between each pair of groups.
      for (i in 1:n) {
        for (j in 1:n) {
          specie_1 <- round(medians[[i]], tol_in_differences)
          specie_2 <- round(medians[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(specie_1, specie_2))) / (sum2(specie_1) + sum2(specie_2))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on median values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == 'SDS') {
      sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        colSds(as.matrix(num_cols))
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      # Calculate Sorensen-Dice dissimilarity between each pair of groups.
      for (i in 1:n) {
        for (j in 1:n) {
          specie_1 <- round(sds[[i]], tol_in_differences)
          specie_2 <- round(sds[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(specie_1, specie_2))) / (sum2(specie_1) + sum2(specie_2))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on standard deviation values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
      
    } else if (grouping_stat == "Weighted mean") {
      weighted_means <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMeans(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_means_i <- round(weighted_means[[i]], tol_in_differences)
          weighted_means_j <- round(weighted_means[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(weighted_means_i, weighted_means_j))) / (sum2(weighted_means_i) + sum2(weighted_means_j))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted mean values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted sd") {
      weighted_sds <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colSds(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_sds_i <- round(weighted_sds[[i]], tol_in_differences)
          weighted_sds_j <- round(weighted_sds[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(weighted_sds_i, weighted_sds_j))) / (sum2(weighted_sds_i) + sum2(weighted_sds_j))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted sd values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    } else if (grouping_stat == "Weighted median") {
      weighted_medians <-  lapply(valid_groups, function(dt_group) {
        num_cols <- dt_group[sapply(dt_group, is.numeric)]
        w_used <- w / sum(w)
        m <- sweep(as.matrix(num_cols), 2, w_used, "*")
        colMedians(m)
      })
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      for (i in 1:n) {
        for (j in 1:n) {
          if (i == j) next
          weighted_medians_i <- round(weighted_medians[[i]], tol_in_differences)
          weighted_medians_j <- round(weighted_medians[[j]], tol_in_differences)
          
          dice_similarity <- (2 * sum2(pmin(weighted_medians_i, weighted_medians_j))) / (sum2(weighted_medians_i) + sum2(weighted_medians_j))
          sorensendice_distance <- 1 - dice_similarity
          distances[i, j] <- round(sorensendice_distance, digits = 7)
          distances[j, i] <- distances[i, j]
        }
      }
      
      if (plot) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(as.dist(dist_obj), method = 'ward.D')
          print(hc)
          hc1 <- hclust(as.dist(dist_obj), method = 'ward.D2')
          print(hc1[["labels"]])
          hc2 <- hclust(as.dist(dist_obj), method = 'single')
          hc3 <- hclust(as.dist(dist_obj), method = 'complete')
          hc4 <- hclust(as.dist(dist_obj), method = 'average')
          hc5 <- hclust(as.dist(dist_obj), method = 'mcquitty')
          hc6 <- hclust(as.dist(dist_obj), method = 'median')
          hc7 <- hclust(as.dist(dist_obj), method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          mtext(paste("Dendrograms on weighted median values of groups in", grouping_var, "with various agglomeration methods using csorensendice"), side = 3, line = -2, outer = TRUE, cex = 1, font = 2)
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for", grouping_var, "not enough items to cluster"))
        }
      }
    }
    result[[grouping_var]] <- list(distances = distances)
  }
  return(result)
}


#' @name pvaluescsore
#' @title Calculate the p_values matrix or matrices (two or more) for each factor inside variable or variables (two or more), using Sorensen-Dice dissimilarities as a base.
#' @description
#' Using the Sorensen-Dice dissimilarity for the dissimilarities calculation, this function takes a dataframe, a variable or variables (two or more), a p_value method such as "bootstrap" and "permutation" and returns the p_values matrix or matrices (two or more) between each pair of factors and a plot or plots (two or more) if the user select TRUE or leaves the parameter without argument.
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Sorensen-Dice dissimilarities matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" and "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....).
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd. Then, we find p-values with the resulting distances.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors is computed, default is 0 (integer number is considered).
#' @return A list containing a matrix or matrices (two or more) of p_values and, optionally, the plot.
#' 
#' @note
#' This function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' pvaluescsore(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 50,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#'    
#' pvaluescsore(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 50)
#' 
#' @export
pvaluescsore <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if ("index" %in% grouping_vars && pvalue.method %in% c("bootstrap", "permutation")) {
    stop("p_values calculation not possible. '", pvalue.method, "' method does not make sense with 'index'")
  }
  
  result_list <- list()
  plot_list <- list()
  excluded_message <- list()
  
  for (idx in seq_along(grouping_vars)) {
    grouping_var <- grouping_vars[idx]
    
    # Sorensen-Dice
    soredice_results <- csorensendice(dataset, as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    distances <- soredice_results[[grouping_var]]$distances
    
    n <- nrow(distances)
    
    null_distances_list <- list()
    
    if (!is.null(seed)) {
      set.seed(seed)
    }
    
    message(paste("Running", pvalue.method, "for", grouping_var, "..."))
    
    prev_p_values <- NULL
    actual_replicas <- 0
    
    for (k in 1:num_replicas) {
      actual_replicas <- k
      
      # Null data generation (Permutation or Bootstrap)
      if (pvalue.method == "permutation") {
        permuted_data <- dataset
        permuted_data[[grouping_var]] <- sample(permuted_data[[grouping_var]], replace = FALSE)
        
        permuted_results <- csorensendice(permuted_data,
                                          as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(permuted_results) && !is.null(permuted_results[[grouping_var]])) {
          null_distances_list[[k]] <- permuted_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
        
      } else if (pvalue.method == "bootstrap") {
        # CORRECTION BUG
        bootstrap_sample <- sample(nrow(dataset), replace = TRUE)
        bootstrap_data <- dataset[bootstrap_sample, ] 
        
        bootstrap_results <- csorensendice(bootstrap_data,
                                           as.formula(paste("~", grouping_var)), plot = FALSE, min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
        
        if (!is.null(bootstrap_results) && !is.null(bootstrap_results[[grouping_var]])) {
          null_distances_list[[k]] <- bootstrap_results[[grouping_var]]$distances
        } else {
          null_distances_list[[k]] <- NULL
        }
      }
      
      # CHECK EARLY STOPPING 
      if (k >= 500 && k %% 500 == 0) {
        
        # Calculate pvalue matrix on metrics until now
        current_p_values <- matrix(NA, nrow = n, ncol = n)
        
        for (i in 1:n) {
          for (j in i:n) {
            if (i == j) next
            
            obs_dist <- distances[i, j]
            reps <- sapply(null_distances_list[1:k], function(m) {
              if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
                return(m[i, j])
              } else {
                return(NA)
              }
            })
            
            valid_reps <- reps[!is.na(reps)]
            if (length(valid_reps) > 0) {
              current_p_values[i, j] <- mean(valid_reps >= obs_dist)
              current_p_values[j, i] <- current_p_values[i, j]
            }
          }
        }
        
        # If we have a previous matrix
        if (!is.null(prev_p_values)) {
          max_diff <- max(abs(current_p_values - prev_p_values), na.rm = TRUE)
          
          if (max_diff < 0.0001) {
            message(paste0("   -> Early stopping at replica ", k, 
                           ": max variation p-value = ", round(max_diff, 4), " (< ", 0.0001, ")"))
            break
          }
        }
        
        prev_p_values <- current_p_values
      }
    }
    
    # Calcolo finale p-values con le repliche effettivamente calcolate
    p_values <- matrix(NA, nrow = n, ncol = n)
    rownames(p_values) <- colnames(p_values) <- rownames(distances)
    
    for (i in 1:n) {
      for (j in i:n) {
        if (i == j) next
        
        obs_dist <- distances[i, j]
        reps <- sapply(null_distances_list[1:actual_replicas], function(m) {
          if (!is.null(m) && nrow(m) >= i && ncol(m) >= j && !is.na(m[i, j])) {
            return(m[i, j])
          } else {
            return(NA)
          }
        })
        
        valid_reps <- reps[!is.na(reps)]
        if (length(valid_reps) == 0) {
          p_values[i, j] <- NA
        } else {
          p_values[i, j] <- round(mean(valid_reps >= obs_dist), digits = 7)
        }
        p_values[j, i] <- p_values[i, j]
      }
    }
    
    result_list[[grouping_var]] <- p_values
    
    excluded_groups <- soredice_results[[grouping_var]]$excluded_groups
    if (length(excluded_groups) > 0 && is.null(excluded_message[[grouping_var]])) {
      excluded_message[[grouping_var]] <- paste("Grouping variable", grouping_var,
                                                "- excluded groups due to insufficient size:",
                                                paste(excluded_groups, collapse = ", "))
      message(excluded_message[[grouping_var]])
    }
  }
  
  return(result_list)
}

#' @name generate_report_csorensendice
#' @title Generate a Microsoft Word document about the Sorensen-Dice dissimilarity matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @description
#' This function takes a dataframe, a factor or factors (two or more) and returns a Microsoft Word document about the Sorensen-Dice dissimilarities matrix or matrices (two or more) and the p-values matrix or matrices (two or more).
#' @param dataset A dataframe.
#' @param formula A variable or variables (two or more) with factors which you want to calculate the Sorensen-Dice dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' @param pvalue.method A p_value method used to calculate the matrix or matrices (two or more), the default value is "permutation". Another method is "bootstrap".
#' @param seed Optionally, set a seed for "bootstrap" or "permutation".
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded.
#' @param num_replicas Number of permutations or bootstraps trials, the default value is 1000.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat When a factor variable is specified, calculate the specified grouping statistic for each factor. Available methods are: mean (arithmetic mean), median and SDS (standard deviations), weighted mean, weighted median or weighted sd.
#' @param w vector of weights for each numeric column; valid if "Weighted mean", "Weighted median" or "Weighted sd" are specified in "grouping_stat".
#' @param tol_in_differences The amount of number after the comma for which the difference in grouping_stat between factors is computed, default is 0 (integer number is considered).
#' @return A Microsoft Word document about the Sorensen-Dice dissimilarities matrix or matrices (two or more) and the p_values matrix or matrices (two or more).
#' 
#' @note
#' About pvalues, this function leverages on an early stopping procedure in which the resulting matrix is printed also if the specified number of replicas is not reached; if every 500 replicas the maximum difference between each p_value does not exceed 0.0001, the function will print the entire matrix, else it continues.
#' 
#' @examples
#' 
#' generate_report_csorensendice(CO2, ~Plant + Type,
#'    pvalue.method = "permutation",
#'    seed = 122,
#'    num_replicas = 10,
#'    grouping_stat = 'median', 
#'    automatic_encoding = TRUE)
#' 
#' generate_report_csorensendice(airquality, ~Ozone,
#'    pvalue.method = 'bootstrap',
#'    na_removal = TRUE, num_replicas = 10)
#' 
#' @export
generate_report_csorensendice <- function(dataset, formula, pvalue.method = "permutation", seed = NULL, min_group_size = 3, num_replicas = 1000, automatic_encoding = TRUE, na_removal = TRUE, grouping_stat = 'mean', w = NULL, tol_in_differences = 0) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a data frame.")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula.")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !identical(grouping_vars, "index")) {
    stop("Some grouping variables are not present in the dataset.")
  }
  
  if (!("index" %in% grouping_vars)) {
    
    sorensendice_results <- csorensendice(dataset, formula, plot = FALSE, 
                                          min_group_size = min_group_size, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    
    distances <- sorensendice_results
    
    
    if (pvalue.method == "permutation") {
      p_values <- pvaluescsore(dataset, formula, pvalue.method = "permutation", seed = seed, min_group_size = min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    } else if (pvalue.method == "bootstrap") {
      p_values <- pvaluescsore(dataset, formula, pvalue.method = "bootstrap", seed = seed, min_group_size, num_replicas = num_replicas, automatic_encoding = automatic_encoding, na_removal = na_removal, grouping_stat = grouping_stat, w = w, tol_in_differences)
    }
    
    # Setup directory for figures within the temp directory (unchanged)
    dir_path <- file.path(tempdir(), "reportcsorensendice_files", "figure-docx")
    if (!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
    }
    
    # Locate the template report
    template_path <- system.file("rmarkdown", "template_report_csorensendice.Rmd", package = "cmahalanobis")
    if (file.exists(template_path)) {
      message("Template found at: ", template_path)
    } else {
      stop("Template not found! Make sure the package 'cmahalanobis' is installed and the template file exists.")
    }
    
    output_file <- file.path(tempdir(), "reportcsorensendice.docx")
    output_path <- tryCatch({
      rmarkdown::render(
        input = template_path,
        output_format = "word_document",
        output_file = output_file,
        params = list(
          distances = distances,
          p_values = p_values) # Pass the results to the template
      )
    }, error = function(e) {
      message("Error during report rendering: ", e$message)
      return(NULL)
    })
    
    if (!is.null(output_path)) {
      message("Temporary report saved in: ", output_path)
      message("If you want to store the document in a permanent path, copy it to the desired location.")
    }
    
    # Clean up temporary files
    unlink(file.path(tempdir(), "reportcsorensendice_files"), recursive = TRUE)
    temp_rmd_path <- file.path(tempdir(), basename(template_path))
    if (file.exists(temp_rmd_path)) {
      unlink(temp_rmd_path)
    }
    
    invisible(output_path)
  } else {
    stop("Report not supported with index due to permutation & bootstrap methods for p_values calculation.")
  }
}

#' @name cpearson
#' @title Calculate the Pearson correlation or dissimilarity for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Pearson correlation or dissimilarity about the factors inside them. You can also select "index" to calculate this statistic between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Pearson correlation or dissimilarity matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the statistic for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat Logical, if TRUE, the Pearson correlation or dissimilarity between factors is printed.
#' @param dissimilarity If TRUE, default, the dissimilarity Pearson's R is displayed.
#' @param t_test If TRUE, statistical significance using the t-student distribution is performed. 
#' @param wcor vector of weights for each column; if NULL, weights will be equal.
#' @return According to the option chosen in formula, with "index" the Pearson' R matrix will be printed; instead, by specifying variables, the Pearson correlations matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' @note
#' If "index" is selected with variables, only correlations between rows are calculated. Therefore, this snippet: "cpearson(mtcars, ~am + carb + index)" will print correlations only considering "index". Optionally, rows with NA values can be omitted. If a group is shorter than another, the longer will be trimmed to reach equal length.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' cpearson(CO2, ~Plant, 
#'    plot = FALSE, 
#'    grouping_stat = TRUE, 
#'    automatic_encoding = TRUE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' cpearson(airquality, ~index, 
#'    plot = FALSE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40,
#'    dissimilarity = TRUE,
#'    t_test = FALSE)
#'    
#' @export
cpearson <- function(dataset, formula, plot = FALSE, min_group_size = 3, method = 'average', max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = TRUE, dissimilarity = FALSE, t_test = FALSE, wcor = NULL) {
  
  if (!is.data.frame(dataset)) {
    stop("The input must be a dataframe")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars)) {
    stop("Some grouping variables are not present in the dataset")
  }
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if ((dissimilarity == FALSE) && (plot == TRUE)) {
    stop("Dendrogram is only possible with dissimilarities")
  }
  
  if (!("index" %in% grouping_vars) && !missing(max_index_sample)) {
    message("max_index_sample is total when we specify grouping_vars")
  }
  
  if (t_test == TRUE && dissimilarity == TRUE) {
    stop("t-test pvalue is only possible with correlation matrices")
  }
  
  if (automatic_encoding == TRUE) {
    dataset_factors <- sapply(dataset, is.factor)
    char_cols <- sapply(dataset, is.character)
    int_cols <- sapply(dataset, is.integer)
    date_cols <- sapply(dataset, function(x) inherits(x, 'Date'))
    dataset[dataset_factors] <- lapply(dataset[dataset_factors], as.numeric)
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specify "index", use the individual mode
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, " rows. A random sampling of ", max_index_sample, " is performed")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    # identify numeric columns
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    if (!is.null(wcor)) {
      vect <- wcor / sum(wcor)
      data_for_dist <- sweep(as.matrix(dataset_imputed[, numeric_cols]), 2, vect, "*")
    } else {
      data_for_dist <- as.matrix(dataset_imputed[, numeric_cols])
      
    }
    
    # Calculate the Pearson R
    res <- cor(data_for_dist, method = 'pearson')
    
    if (dissimilarity == TRUE) {
      res <- 1 - abs(res)
    }
    
    res_list <- list(index = list(distances = res))
    
    if (t_test == TRUE) {
      t <- res * sqrt((nrow(data_for_dist)-2) / (1 - res^2))
      test_pvalue <- 2 * pt(-abs(t), df = nrow(data_for_dist) - 2)
      res_list$index$p_values <- test_pvalue
    }
    
    dendrogram <- as.dist(res)
    
    if (plot) {
      hc <- hclust(dendrogram, method = method)
      if (dissimilarity == TRUE) {
        plot(hc, main = "Cluster dissimilarity dendrogram on index considering Pearson correlation")
      } else {
        plot(hc, main = "Cluster correlation dendrogram on index considering Pearson correlation")
      }
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hc)
    }
    
    return(res_list)
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  }
  
  result <- list()
  
  for (grouping_var in grouping_vars) {
    
    p_values <- NULL
    
    groups <- split(dt, dt[[grouping_var]])
    group_size <- sapply(groups, nrow)
    valid_groups <- groups[group_size >= min_group_size]
    
    if (length(valid_groups) < 2) {
      message("Not enough valid groups for grouping variable: ", grouping_var, " - skipping.")
      next
    }
    
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == TRUE) {
      if (!is.null(wcor)) {
        COLS <- lapply(valid_groups, function(dt_group) {
          vect <- (wcor / sum(wcor))
          num_cols <- sweep(dt_group[sapply(dt_group, is.numeric)], 2, vect, "*")
          as.matrix(num_cols)
        })
      } else {
        COLS <- lapply(valid_groups, function(dt_group) {
          num_cols <- dt_group[sapply(dt_group, is.numeric)]
          as.matrix(num_cols)
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:n) {
        cols_i <- as.vector(COLS[[i]])
        for (j in 1:n) {
          if (i != j) {
            cols_j <- as.vector(COLS[[j]])
            idx <- min(length(cols_i), length(cols_j))
            cols_i <- cols_i[1:idx]
            cols_j <- cols_j[1:idx]
            corr_ij <- cor(cols_i, cols_j, method = 'pearson')
            if (dissimilarity == TRUE) {
              corr_ij <- 1 - abs(corr_ij)
            }
            distances[i, j] <- round(corr_ij, digits = 7)
            distances[j, i] <- distances[i, j]
          }
        }
      }
      
      diag(distances) <- 1
      
      if (t_test == TRUE) {
        N <- length(cols_i)
        t <- distances * sqrt((N-2) / (1 - distances^2))
        test_pvalue <- 2 * pt(-abs(t), df = N - 2)
        p_values <- test_pvalue
        diag(p_values) <- 1.0
      }
      
      if (plot == TRUE) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3, 3))
          on.exit(par(op), add = TRUE)
          hc <- hclust(dist_obj, method = 'ward.D')
          print(hc)
          hc1 <- hclust(dist_obj, method = 'ward.D2')
          print(hc1[['labels']])
          hc2 <- hclust(dist_obj, method = 'single')
          hc3 <- hclust(dist_obj, method = 'complete')
          hc4 <- hclust(dist_obj, method = 'average')
          hc5 <- hclust(dist_obj, method = 'mcquitty')
          hc6 <- hclust(dist_obj, method = 'median')
          hc7 <- hclust(dist_obj, method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          if (dissimilarity == FALSE) {
            mtext(paste("Correlation dendrogram on groups in: ", grouping_var, "with various agglomeration method using cpearson"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          } else {
            mtext(paste("Dissimilarity dendrogram on groups in: ", grouping_var, "with various agglomeration method using cpearson"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          }
          par(mfrow = c(1, 1))
        } else {
          message(paste("Skipping plot for: ", grouping_var, "not enough item to cluster"))
        }
      }
      
      result[[grouping_var]] <- list(distances = distances, p_values = p_values)
    }
  }
  return(result)
}

#' @name cspearman
#' @title Calculate the Spearman correlation or dissimilarity for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Spearman correlation or dissimilarity about the factors inside them. You can also select "index" to calculate this statistic between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Spearman correlation or dissimilarity matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the statistic for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat Logical, if TRUE, the Spearman correlation or dissimilarity between factors is printed.
#' @param dissimilarity If TRUE, default, the dissimilarity is displayed.
#' @param t_test If TRUE, statistical significance using the t-student distribution is performed. 
#' @param wcor vector of weights for each column; if NULL, weights will be equal.
#' @return According to the option chosen in formula, with "index" the Spearman matrix will be printed; instead, by specifying variables, the Spearman correlations matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' @note
#' If "index" is selected with variables, only correlations between rows are calculated. Therefore, this snippet: "cspearman(mtcars, ~am + carb + index)" will print correlations only considering "index". Optionally, rows with NA values can be omitted and negative values are transformed in 0. If a group is shorter than another, the longer will be trimmed to reach equal length.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' cspearman(CO2, ~Plant, 
#'    plot = FALSE, 
#'    grouping_stat = TRUE, 
#'    automatic_encoding = TRUE, wcor = c(1,2,3,5,10), dissimilarity = FALSE)
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#'  
#' cspearman(airquality, ~index, 
#'    plot = FALSE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40,
#'    dissimilarity = TRUE,
#'    t_test = FALSE)
#'    
#' @export
cspearman <- function(dataset, formula, plot = FALSE, min_group_size = 3, method = 'average', max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = TRUE, dissimilarity = FALSE, t_test = TRUE, wcor = NULL) {
  
  if (!(is.data.frame(dataset))) {
    stop("The input must be a dataframe")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula")
  }
  
  if(!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars)) {
    stop("Some grouping variables are not present in the dataset")
  }
  
  if (!("index" %in% grouping_vars) && !missing(method)) {
    message("When grouping variable is not index, we use all agglomeration methods")
  }
  
  if ((dissimilarity == FALSE) && (plot == TRUE)) {
    stop("Dendrogram is only possible with dissimilarities")
  }
  
  if (t_test == TRUE && dissimilarity == TRUE) {
    stop("t-test pvalue is only possible with correlation matrices")
  }
  
  if (automatic_encoding == TRUE) {
    dataset_factors <- sapply(dataset, is.factor)
    char_cols <- sapply(dataset, is.character)
    int_cols <- sapply(dataset, is.integer)
    date_cols <- sapply(dataset, function(x) inherits(x, 'Date'))
    dataset[dataset_factors] <- lapply(dataset[dataset_factors], as.numeric)
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specify "index", use the individual mode
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, "rows. A random sampling of ", max_index_sample, "is performed")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # identify numeric columns
    if (!is.null(wcor)) {
      vect <- wcor / sum(wcor)
      data_for_dist <- sweep(dataset_imputed[, numeric_cols, drop = FALSE], 2, vect, "*")
    } else {
      data_for_dist <- dataset_imputed[, numeric_cols, drop = FALSE]
    }
    
    # Calculate the Spearman Rho
    res <- cor(data_for_dist, method = 'spearman')
    
    if (dissimilarity == TRUE) {
      res <- 1 - abs(res)
    }
    
    res_list <- list(index = list(distances = res))
    
    if (t_test == TRUE) {
      t <- res * sqrt( (nrow(data_for_dist) - 2) / (1 - res^2) )
      test_pvalue <- 2 * pt(-abs(t), df = nrow(data_for_dist) - 2)
      p_values <- test_pvalue
    }
    
    dendrogram <- as.dist(res)
    
    if (plot == TRUE) {
      hc <- hclust(dendrogram, method = method)
      if (dissimilarity == TRUE) {
        plot(hc, main = "Cluster dissimilarity dendrogram on index considering Spearman correlation")
      }
      else if (dissimilarity == FALSE) {
        plot(hc, main = "Cluster correlation dendrogram on index considering Spearman correlation")
      }
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hc)
    }
    return(res_list)
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  } else {
    dt <- dt
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    
    p_values <- NULL
    
    groups <- split(dt, dt[[grouping_var]])
    group_size <- sapply(groups, nrow)
    valid_groups <- groups[group_size >= min_group_size]
    
    if (length(valid_groups) < 2) {
      suppressWarnings(paste("Not enough valid groups for grouping variable: ", grouping_var, "- skipping"))
      next
    }
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == TRUE) {
      if (!is.null(wcor)) {
        COLS <- lapply(valid_groups, function(dt_group) {
          vect <- (wcor / sum(wcor))
          num_cols <-  sweep(dt_group[sapply(dt_group, is.numeric)],2, vect, "*")
          as.matrix(num_cols)
        })
      } else {
        COLS <- lapply(valid_groups, function(dt_group) {
          num_cols <- dt_group[sapply(dt_group, is.numeric)]
          as.matrix(num_cols)
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:n) {
        cols_i <- as.vector(COLS[[i]])
        for (j in 1:n) {
          if (i != j) {
            cols_j <- as.vector(COLS[[j]])
            idx <- min(length(cols_i), length(cols_j))
            cols_i <- cols_i[1:idx]
            cols_j <- cols_j[1:idx]
            corr_ij <- cor(cols_i, cols_j, method = 'spearman')
            if (dissimilarity == TRUE) {
              corr_ij <- 1 - abs(corr_ij)
            }
            distances[i, j] <- round(corr_ij, digits = 7)
            distances[j, i] <- distances[i, j]
          }
        }
      }
      diag(distances) <- 1
      
      if (t_test == TRUE) {
        cor_matrix <- distances
        N <- length(as.vector(COLS[[1]]))
        t <- cor_matrix * sqrt((N - 2) / (1 - cor_matrix^2))
        p_values <- 2 * pt(-abs(t), df = N - 2)
        diag(p_values) <- 1.0
      }
      
      if (plot == TRUE) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3,3))
          hc <- hclust(dist_obj, method = 'ward.D')
          print(hc)
          hc1 <- hclust(dist_obj, method = 'ward.D2')
          print(hc1[['labels']])
          hc2 <- hclust(dist_obj, method = 'single')
          hc3 <- hclust(dist_obj, method = 'complete')
          hc4 <- hclust(dist_obj, method = 'average')
          hc5 <- hclust(dist_obj, method = 'mcquitty')
          hc6 <- hclust(dist_obj, method = 'median')
          hc7 <- hclust(dist_obj, method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          if (dissimilarity == FALSE) { 
            mtext(paste("Correlation dendrogram on groups in: ", grouping_var, "with various agglomeration method using cspearman"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          } else if (dissimilarity == TRUE) {
            mtext(paste("Dissimilarity dendrogram on groups in: ", grouping_var, "with various agglomeration method using cspearman"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          }
          par(mfrow = c(1,1))
        } else {
          message(paste("Skipping plot for: ", grouping_var, "not enough item to cluster"))
        }
      }
      
      rownames(distances) <- colnames(distances) <- group_names
      
      result[[grouping_var]] <- list(distances = distances, p_values = p_values)
    }
  }
  return(result)
  
}

#' @name ckendall
#' @title Calculate the Kendall correlation or dissimilarity for each pair of factors or for the index.
#' @description
#' This function takes a dataframe and a variable or variables (two or more) in input, and returns a matrix or matrices (two or more) with the Kendall correlation or dissimilarity about the factors inside them. You can also select "index" to calculate this statistic between each row. 
#' @param dataset A dataframe.
#' @param formula The index of the dataframe, otherwise a variable or variables (two or more) with factors which you want to calculate the Kendall correlation or dissimilarity matrix or matrices (two or more). 
#' @param plot Logical, if TRUE, dendrograms with various agglomeration metrics for factors (two or more) are displayed. With "index" in formula, a dendrogram considering the observation is displayed.
#' @param min_group_size Minimum group size to maintain. The default value is 3, therefore groups, inside variables, with less than 3 observations will be discarded. For "index", this value is always 1.
#' @param method The agglomeration method for calculating dissimilarities between observations. Available methods are "ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median" or "centroid".
#' @param max_index_sample A number of random samples from a dataset for which you want to calculate the statistic for index mode, useful with very large dataset.
#' @param automatic_encoding Logical, if TRUE, names inside factor variables will be transformed in numbers with ordinal order (1,2,....). 
#' @param na_removal Logical, if TRUE, missing value removal on rows is performed.
#' @param grouping_stat Logical, if TRUE, the Kendall correlation or dissimilarity between factors is printed.
#' @param dissimilarity If TRUE, default, the dissimilarity is displayed.
#' @param z_test If TRUE, statistical significance using the standard normal distribution is performed.
#' @param wcor vector of weights for each column; if NULL, weights will be equal.
#' @return According to the option chosen in formula, with "index" the Kendall matrix will be printed; instead, by specifying variables, the Kendall correlations matrix or matrices (two or more) between each pair of groups and, optionally, the plot or plots (two or more) will be printed.
#' @note
#' If "index" is selected with variables, only correlations between rows are calculated. Therefore, this snippet: "ckendall(mtcars, ~am + carb + index)" will print correlations only considering "index". Optionally, rows with NA values can be omitted. If a group is shorter than another, the longer will be trimmed to reach equal length.
#' 
#' @examples
#' # Example with the CO2 dataset
#' 
#' table(CO2$Plant)
#' 
#' ckendall(CO2, ~Plant, 
#'    plot = FALSE, 
#'    grouping_stat = TRUE, 
#'    automatic_encoding = TRUE, dissimilarity = FALSE
#'    , wcor = rep(1,5))
#'
#' # Example with the airquality dataset
#' 
#' summary(airquality)
#' 
#' ckendall(airquality, ~index, 
#'    plot = FALSE, 
#'    na_removal = TRUE, 
#'    max_index_sample = 40,
#'    dissimilarity = TRUE,
#'    z_test = FALSE)
#'    
#' @export
ckendall <- function(dataset, formula, plot = FALSE, min_group_size = 3, method = 'average', max_index_sample = NULL, automatic_encoding = FALSE, na_removal = FALSE, grouping_stat = TRUE, dissimilarity = FALSE, z_test = TRUE, wcor = NULL) {
  
  if (!(is.data.frame(dataset))) {
    stop("The input must be a dataframe")
  }
  
  grouping_vars <- all.vars(formula)
  if (length(grouping_vars) == 0) {
    stop("At least one grouping variable must be specified in the formula")
  }
  
  if (!all(grouping_vars %in% names(dataset)) && !("index" %in% grouping_vars)) {
    stop("Some grouping variables are not present in the dataset")
  }
  
  if ((dissimilarity == FALSE) && (plot == TRUE)) {
    stop("Dendrogram is only possible with dissimilarities")
  }
  
  if (z_test == TRUE && dissimilarity == TRUE) {
    stop("z-test pvalue is only possible with correlation matrices")
  }
  
  if (automatic_encoding == TRUE) {
    dataset_factors <- sapply(dataset, is.factor)
    char_cols <- sapply(dataset, is.character)
    int_cols <- sapply(dataset, is.integer)
    date_cols <- sapply(dataset, function(x) inherits(x, 'Date'))
    dataset[dataset_factors] <- lapply(dataset[dataset_factors], as.numeric)
    dataset[char_cols] <- lapply(dataset[char_cols], function(x) as.numeric(as.factor(x)))
    dataset[int_cols] <- lapply(dataset[int_cols], function(x) as.numeric(as.factor(x)))
    dataset[date_cols] <- lapply(dataset[date_cols], function(x) as.numeric(as.factor(x)))
  }
  
  # If the user specify "index", use the individual mode
  if ("index" %in% grouping_vars) {
    if (!("index" %in% names(dataset))) {
      message("Formula '~index' was used. In 'index' mode, 'min_group_size' is always 1.")
    }
    
    if (na_removal == TRUE) {
      dataset_imputed <- na.omit(dataset)
    } else {
      dataset_imputed <- dataset
    }
    
    if (!missing(max_index_sample)) {
      n_total <- nrow(dataset_imputed)
      if (n_total > max_index_sample) {
        message("Dataset of ", n_total, "rows. A random sampling of ", max_index_sample, "is performed")
        set.seed(111)
        idx_sample <- sample(seq_len(n_total), max_index_sample)
        dataset_imputed <- dataset_imputed[idx_sample, ]
      }
    }
    
    numeric_cols <- sapply(dataset_imputed, is.numeric)
    
    # identify numeric columns
    if (!is.null(wcor)) {
      vect <- wcor / sum(wcor)
      data_for_dist <- sweep(dataset_imputed[, numeric_cols, drop = FALSE], 2, vect, "*")
    } else {
      data_for_dist <- dataset_imputed[, numeric_cols, drop = FALSE]
    }
    
    # Calculate the Kendall tau
    res <- cor(data_for_dist, method = 'kendall')
    
    if (dissimilarity == TRUE) {
      res <- (1 - abs(res))
    }
    
    res_list <- list(index = list(distances = res))
    
    if (z_test == TRUE) {
      if (nrow(data_for_dist) < 10) {
        message("z-test is reliable only if observations are 10 or more")
      }
      n <- nrow(data_for_dist)
      z <- (3 * res) * (sqrt(n * (n - 1)) / (sqrt(2 * ((2 * n) + 5))))
      test_zvalue <- 2 * pnorm(-abs(z), mean = 0, sd = 1)
      res_list$index$p_values <- test_zvalue
    }
    
    dendrogram <- as.dist(res)
    
    if (plot == TRUE) {
      hc <- hclust(dendrogram, method = method)
      if (dissimilarity == TRUE) {
        plot(hc, main = "Cluster dissimilarity dendrogram on index considering Kendall correlation")
      } else {
        plot(hc, main = "Cluster correlation dendrogram on index considering Kendall correlation")
      }
      tryCatch({
        suppressWarnings(x <- identify(hc))
      }, error = function(e) {
        message("cut of the tree not possible due to few observations")
      })
      print(hc)
    }
    return(res_list)
  }
  
  dt <- as.data.frame(dataset)
  if (na_removal == TRUE) {
    dt <- na.omit(dt)
  }
  
  result <- list()
  plot_list <- list()
  
  for (grouping_var in grouping_vars) {
    
    p_values <- NULL
    
    groups <- split(dt, dt[[grouping_var]])
    group_size <- sapply(groups, nrow)
    valid_groups <- groups[group_size >= min_group_size]
    
    if (length(valid_groups) < 2) {
      message("Not enough valid groups for grouping variable: ", grouping_var, " - skipping")
      next
    }
    group_names <- names(valid_groups)
    n <- length(valid_groups)
    
    if (grouping_stat == TRUE) {
      
      if (!is.null(wcor)) {
        COLS <- lapply(valid_groups, function(dt_group) {
          vect <- (wcor / sum(wcor))
          num_cols <- sweep(dt_group[sapply(dt_group, is.numeric)], 2, vect, "*")
          as.matrix(num_cols)
        })
      } else {
        COLS <- lapply(valid_groups, function(dt_group) {
          num_cols <- dt_group[sapply(dt_group, is.numeric)]
          as.matrix(num_cols)
        })
      }
      
      distances <- matrix(0, nrow = n, ncol = n)
      rownames(distances) <- colnames(distances) <- group_names
      
      for (i in 1:n) {
        cols_i <- as.vector(COLS[[i]])
        for (j in 1:n) {
          if (i != j) {
            cols_j <- as.vector(COLS[[j]])
            idx <- min(length(cols_i), length(cols_j))
            cols_i <- cols_i[1:idx]
            cols_j <- cols_j[1:idx]
            corr_ij <- cor(cols_i, cols_j, method = 'kendall')
            if (dissimilarity == TRUE) {
              corr_ij <- 1 - abs(corr_ij)
            }
            distances[i, j] <- round(corr_ij, digits = 7)
            distances[j, i] <- distances[i, j]
          }
        }
      }
      
      diag(distances) <- 1
      
      if (z_test == TRUE) {
        cor_matrix <- distances
        diag(cor_matrix) <- NA
        
        N <- length(as.vector(COLS[[1]]))
        
        z <- (3 * cor_matrix) * (sqrt(N * (N - 1)) / (sqrt(2 * ((2 * N) + 5))))
        p_values <- 2 * pnorm(-abs(z), mean = 0, sd = 1)
        diag(p_values) <- 1.0
      }
      
      if (plot == TRUE) {
        dist_obj <- as.dist(distances)
        if (attr(dist_obj, "Size") > 2) {
          op <- par(mfrow = c(3, 3))
          on.exit(par(op), add = TRUE)
          hc <- hclust(dist_obj, method = 'ward.D')
          print(hc)
          hc1 <- hclust(dist_obj, method = 'ward.D2')
          print(hc1[['labels']])
          hc2 <- hclust(dist_obj, method = 'single')
          hc3 <- hclust(dist_obj, method = 'complete')
          hc4 <- hclust(dist_obj, method = 'average')
          hc5 <- hclust(dist_obj, method = 'mcquitty')
          hc6 <- hclust(dist_obj, method = 'median')
          hc7 <- hclust(dist_obj, method = 'centroid')
          plot(hc, main = " ")
          plot(hc1, main = " ")
          plot(hc2, main = " ")
          plot(hc3, main = " ")
          plot(hc4, main = " ")
          plot(hc5, main = " ")
          plot(hc6, main = " ")
          plot(hc7, main = " ")
          if (dissimilarity == FALSE) {
            mtext(paste("Correlation dendrogram on groups in: ", grouping_var, "with various agglomeration method using ckendall"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          } else {
            mtext(paste("Dissimilarity dendrogram on groups in: ", grouping_var, "with various agglomeration method using ckendall"), side = 3, outer = TRUE, cex = 1, font = 2, line = -2)
          }
          par(mfrow = c(1, 1))
        } else {
          message(paste("Skipping plot for: ", grouping_var, "not enough item to cluster"))
        }
      }
      
      result[[grouping_var]] <- list(distances = distances, p_values = p_values)
    }
  }
  return(result)
}
