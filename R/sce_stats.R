#' Get Log-normalized Expression
#'
#' Existing size factors are used if present, otherwise library sizes.
#'
#' @param object A SingleCellExperiment object
#'
#' @return a SingleCellExperiment object with centered size factors and a
#' logcounts assay
#' @noRd
log_normalize <- function(object) {
    size_factors <- sizeFactors(object)
    if (is.null(size_factors)) {
        size_factors <- computeRnaQcMetrics(counts(object), list())$sum
    }
    if (anyNA(size_factors) || any(size_factors <= 0)) {
        stop("size factors should be positive")
    }
    size_factors <- centerSizeFactors(size_factors)
    sizeFactors(object) <- size_factors
    logcounts(object) <- normalizeCounts(counts(object), size_factors, 
                                         delayed = FALSE)
    return(object)
}

#' Add Quality Control Metrics for Each Cell
#'
#' Columns that are already present are replaced.
#'
#' @param object A SingleCellExperiment object
#' @param subsets named list of logical vectors, each selecting features
#'
#' @return a SingleCellExperiment object with the metrics in its colData: sum, 
#' detected, `subsets_<name>_*`, `altexps_<name>_*` and total
#' @noRd
add_cell_qc <- function(object, subsets = list()) {
    count_cells <- function(x) {
        metrics <- computeRnaQcMetrics(x, list())
        list(sum = metrics$sum, detected = metrics$detected)
    }

    main <- count_cells(counts(object))
    metrics <- list(sum = main$sum, detected = main$detected)

    for (subset_name in names(subsets)) {
        in_subset <- subsets[[subset_name]]
        prefix <- paste0("subsets_", subset_name)
        current <- count_cells(counts(object)[in_subset, , drop = FALSE])
        metrics[[paste0(prefix, "_sum")]] <- current$sum
        metrics[[paste0(prefix, "_detected")]] <- current$detected
        metrics[[paste0(prefix, "_percent")]] <- 100 * current$sum / main$sum
        rowData(object)[[prefix]] <- in_subset
    }

    has_counts <- map_lgl(altExpNames(object), function(alt_exp_name) {
        "counts" %in% assayNames(altExp(object, alt_exp_name))
    })
    alt_exp_names <- altExpNames(object)[has_counts]
    alt_metrics <- map(alt_exp_names, function(alt_exp_name) {
        count_cells(counts(altExp(object, alt_exp_name)))
    })
    total <- Reduce(`+`, map(alt_metrics, "sum"), main$sum)
    for (i in seq_along(alt_exp_names)) {
        prefix <- paste0("altexps_", alt_exp_names[[i]])
        current <- alt_metrics[[i]]
        metrics[[paste0(prefix, "_sum")]] <- current$sum
        metrics[[paste0(prefix, "_detected")]] <- current$detected
        metrics[[paste0(prefix, "_percent")]] <- 100 * current$sum / total
    }
    metrics$total <- total

    colData(object)[names(metrics)] <- metrics
    return(object)
}

#' Find Highly Variable Features
#'
#' Features with more variance than expected from the mean-variance trend
#'
#' @param object A SingleCellExperiment object
#' @param block optional grouping of cells. The trend is fitted within each
#' group and groups are weighted equally.
#' @param prop optional proportion of the variable features to keep
#'
#' @return names of the variable features, most variable first
#' @noRd
find_variable_features <- function(object, block = NULL, prop = NULL) {
    stats <- modelGeneVariances(logcounts(object), block = block, 
                                block.weight.policy = "equal")$statistics
    ranking <- order(stats$residuals, decreasing = TRUE)
    variable <- ranking[which(stats$residuals[ranking] > 0)]
    if (!is.null(prop)) {
        variable <- head(variable, round(prop * length(variable)))
    }
    return(rownames(object)[variable])
}

#' Test for Marker Features Between Groups of Cells
#'
#' Every pair of groups is compared with a two-sided test. For each group, the
#' p-values from its comparisons are combined with Simes' method, so a feature 
#' is a marker if it differs from any other group.
#'
#' @param x matrix of log-normalized expression
#' @param groups group of each cell, cells with missing groups are ignored
#' @param test "t" (Welch t-test), "wilcox" (Wilcoxon rank-sum test) or
#' "binom" (binomial test on the number of cells with detected expression)
#'
#' @return a named list with a data frame for each group, containing p.value, 
#' FDR and the effect in the comparison with the lowest p-value: summary.AUC 
#' for "wilcox", otherwise summary.logFC. Positive log fold changes mean higher 
#' expression in the group.
#' @noRd
find_group_markers <- function(x, groups, test = c("t", "wilcox", "binom")) {
    test <- match.arg(test)
    groups <- factor(groups)
    if (nlevels(groups) < 2) {
        stop("need at least two groups of cells to find markers")
    }
    keep <- !is.na(groups)
    x <- x[, keep, drop = FALSE]
    groups <- groups[keep]

    compare <- switch(test, 
                      t = compare_t(x, groups),
                      wilcox = compare_wilcox(x, groups),
                      binom = compare_binom(x, groups))
    # reversing a comparison changes the direction of the effect only
    reverse <- if (test == "wilcox") function(effect) 1 - effect else `-`
    effect_name <- if (test == "wilcox") "summary.AUC" else "summary.logFC"

    group_names <- levels(groups)
    empty <- matrix(NA_real_, nrow(x), length(group_names), 
                    dimnames = list(NULL, group_names))
    log_p <- effects <- map(set_names(group_names), function(group) empty)
    for (pair in combn(group_names, 2, simplify = FALSE)) {
        first <- pair[[1]]
        second <- pair[[2]]
        result <- compare(first, second)
        log_p[[first]][, second] <- log_p[[second]][, first] <- result$log_p
        effects[[first]][, second] <- result$effect
        effects[[second]][, first] <- reverse(result$effect)
    }

    map(set_names(group_names), function(group) {
        others <- setdiff(group_names, group)
        summarize_comparisons(log_p[[group]][, others, drop = FALSE], 
                              effects[[group]][, others, drop = FALSE], 
                              rownames(x), effect_name)
    })
}

# log of the two-sided p-value, given the logs of both one-sided p-values
two_sided <- function(lower, upper) pmin(pmin(lower, upper) + log(2), 0)

compare_t <- function(x, groups) {
    stats <- modelGeneVariances(x, block = groups, fit.trend = FALSE)$per.block
    n_cells <- table(groups)
    function(first, second) {
        n <- as.numeric(n_cells[c(first, second)])
        difference <- stats[[first]]$means - stats[[second]]$means
        if (any(n < 2)) {
            return(list(effect = difference, 
                        log_p = rep(NA_real_, length(difference))))
        }
        # a small minimum variance avoids infinite t-statistics
        error1 <- pmax(stats[[first]]$variances, 1e-8) / n[[1]]
        error2 <- pmax(stats[[second]]$variances, 1e-8) / n[[2]]
        error <- error1 + error2
        df <- error^2 / (error1^2 / (n[[1]] - 1) + error2^2 / (n[[2]] - 1))
        list(effect = difference, 
             log_p = two_sided(
                 pt(difference / sqrt(error), df, log.p = TRUE),
                 pt(difference / sqrt(error), df, lower.tail = FALSE, 
                    log.p = TRUE)))
    }
}

compare_wilcox <- function(x, groups, chunk_size = 1000) {
    # features are ranked in chunks, because ranking needs a dense matrix
    chunks <- split(seq_len(nrow(x)), 
                    ceiling(seq_len(nrow(x)) / chunk_size))
    function(first, second) {
        in_first <- which(groups == first)
        in_second <- which(groups == second)
        n1 <- as.numeric(length(in_first))
        n2 <- as.numeric(length(in_second))
        n <- n1 + n2
        chunk_stats <- map(chunks, function(rows) {
            values <- as.matrix(x[rows, c(in_first, in_second), drop = FALSE])
            lowest <- rowRanks(values, ties.method = "min")
            highest <- rowRanks(values, ties.method = "max")
            ranks <- (lowest + highest) / 2
            tied <- highest - lowest + 1
            list(rank_sum = rowSums(ranks[, seq_len(n1), drop = FALSE]),
                 ties = rowSums(tied^2 - 1))
        })
        u <- unlist(map(chunk_stats, "rank_sum"), use.names = FALSE) - 
            n1 * (n1 + 1) / 2
        ties <- unlist(map(chunk_stats, "ties"), use.names = FALSE)
        # normal approximation, with corrections for ties and continuity
        sigma <- sqrt(n1 * n2 / 12 * (n + 1 - ties / (n * (n - 1))))
        sigma <- pmax(sigma, 1e-8)
        shift <- u - n1 * n2 / 2
        list(effect = u / (n1 * n2), 
             log_p = two_sided(
                 pnorm((shift + 0.5) / sigma, log.p = TRUE),
                 pnorm((shift - 0.5) / sigma, lower.tail = FALSE, 
                       log.p = TRUE)))
    }
}

compare_binom <- function(x, groups) {
    detected <- map(set_names(levels(groups)), function(group) {
        in_group <- x[, which(groups == group), drop = FALSE]
        unname(aggregateAcrossCells(in_group, 
                                    list(rep(1L, ncol(in_group))))$detected[, 1])
    })
    n_cells <- table(groups)
    function(first, second) {
        n1 <- as.numeric(n_cells[[first]])
        n2 <- as.numeric(n_cells[[second]])
        detected1 <- detected[[first]]
        detected2 <- detected[[second]]
        # the pseudocount is scaled to the size of each group
        pseudo1 <- 2 * n1 / (n1 + n2)
        pseudo2 <- 2 * n2 / (n1 + n2)
        proportion1 <- (detected1 + pseudo1) / (n1 + 2 * pseudo1)
        proportion2 <- (detected2 + pseudo2) / (n2 + 2 * pseudo2)
        size <- detected1 + detected2
        expected <- n1 / (n1 + n2)
        list(effect = log2(proportion1) - log2(proportion2), 
             log_p = two_sided(
                 pbinom(detected1, size, expected, log.p = TRUE),
                 pbinom(detected1 - 1, size, expected, lower.tail = FALSE, 
                        log.p = TRUE)))
    }
}

# combine one group's comparisons, given matrices with a column for each
summarize_comparisons <- function(log_p, effects, features, effect_name) {
    combined <- apply(log_p, 1, function(p) {
        p <- sort(p)
        if (length(p) == 0) NA_real_ else min(p + log(length(p) / seq_along(p)))
    })
    ranks <- apply(log_p, 2, rank, ties.method = "first", na.last = "keep")
    ranks <- matrix(ranks, nrow = nrow(log_p))
    best_rank <- apply(ranks, 1, function(r) min(r, Inf, na.rm = TRUE))
    best <- apply(log_p, 1, function(p) which.min(p)[1])

    # Benjamini-Hochberg on the log scale, so tiny p-values keep their order
    n_tested <- sum(!is.na(combined))
    decreasing <- order(combined, decreasing = TRUE, na.last = NA)
    log_fdr <- rep(NA_real_, length(combined))
    log_fdr[decreasing] <- cummin(
        combined[decreasing] + log(n_tested / rev(seq_len(n_tested))))

    markers <- data.frame(p.value = exp(combined), 
                          FDR = exp(pmin(log_fdr, 0)))
    markers[[effect_name]] <- effects[cbind(seq_along(best), best)]
    rownames(markers) <- features
    markers[order(best_rank), , drop = FALSE]
}
