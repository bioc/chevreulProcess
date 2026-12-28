data("small_example_dataset")
example_logcounts <- as.matrix(logcounts(small_example_dataset))
example_clusters <- small_example_dataset$gene_snn_res.1

test_that("t-test markers match stats::t.test", {
    x <- example_logcounts[seq(20), ]
    groups <- ifelse(example_clusters == 1, "a", "b")
    markers <- find_group_markers(x, groups, "t")$a[rownames(x), ]
    expected <- lapply(rownames(x), function(gene) {
        t.test(x[gene, groups == "a"], x[gene, groups == "b"])
    })
    expect_equal(markers$p.value, vapply(expected, `[[`, 1, "p.value"))
    expect_equal(markers$summary.logFC, 
                 vapply(expected, function(e) -diff(unname(e$estimate)), 1))
    expect_equal(markers$FDR, p.adjust(markers$p.value, "BH"))
})

test_that("Wilcoxon markers match stats::wilcox.test with ties", {
    x <- round(example_logcounts[seq(20), ])
    groups <- ifelse(example_clusters == 1, "a", "b")
    markers <- find_group_markers(x, groups, "wilcox")$a[rownames(x), ]
    expected <- lapply(rownames(x), function(gene) {
        wilcox.test(x[gene, groups == "a"], x[gene, groups == "b"], 
                    exact = FALSE)
    })
    expect_equal(markers$p.value, 
                 pmin(vapply(expected, `[[`, 1, "p.value"), 1))
    n_pairs <- sum(groups == "a") * sum(groups == "b")
    expect_equal(markers$summary.AUC, 
                 vapply(expected, function(e) unname(e$statistic), 1) / n_pairs)
})

test_that("Wilcoxon markers do not depend on the chunk size", {
    groups <- factor(ifelse(example_clusters == 1, "a", "b"))
    expect_equal(compare_wilcox(example_logcounts, groups, 7)("a", "b"),
                 compare_wilcox(example_logcounts, groups)("a", "b"))
})

test_that("binomial markers count cells with detected expression", {
    x <- rbind(up = rep(c(1, 0), c(10, 10)), same = rep(1, 20))
    markers <- find_group_markers(x, rep(c("a", "b"), each = 10), "binom")
    expect_equal(markers$a["up", "p.value"], 2 * 0.5^10)
    expect_equal(markers$a["same", "p.value"], 1)
    expect_equal(markers$a["up", "summary.logFC"], log2(11 / 12) - log2(1 / 12))
    expect_equal(markers$b["up", "summary.logFC"], 
                 -markers$a["up", "summary.logFC"])
})

test_that("markers of several groups combine p-values with Simes' method", {
    x <- example_logcounts[seq(20), ]
    pair_p <- function(other) {
        keep <- example_clusters %in% c(1, other)
        markers <- find_group_markers(x[, keep], 
                                      as.character(example_clusters[keep]))
        markers[["1"]][rownames(x), "p.value"]
    }
    pairs <- vapply(2:5, pair_p, numeric(20))
    expected <- apply(pairs, 1, function(p) min(sort(p) * 4 / seq_len(4)))
    markers <- find_group_markers(x, example_clusters)
    expect_named(markers, as.character(1:5))
    expect_equal(markers[["1"]][rownames(x), "p.value"], expected)
})

test_that("markers are the same for sparse and dense matrices", {
    sparse <- Matrix::Matrix(example_logcounts, sparse = TRUE)
    for (test in c("t", "wilcox", "binom")) {
        expect_equal(find_group_markers(sparse, example_clusters, test),
                     find_group_markers(example_logcounts, example_clusters, 
                                        test))
    }
})

test_that("markers tolerate missing labels, unused levels and single cells", {
    x <- example_logcounts[seq(20), seq(41)]
    groups <- factor(rep(c("a", "b", "single", NA), c(18, 18, 1, 4)), 
                     levels = c("a", "b", "single", "unused"))
    markers <- find_group_markers(x, groups)
    expect_named(markers, c("a", "b", "single"))
    expect_false(anyNA(markers$a))
    expect_true(all(is.na(markers$single$p.value)))
    expect_error(find_group_markers(x, rep("a", 41)), "at least two groups")
})

test_that("log_normalize divides by centered size factors", {
    object <- log_normalize(small_example_dataset)
    expect_equal(mean(sizeFactors(object)), 1)
    expect_equal(as.matrix(logcounts(object)), 
                 log2(t(t(as.matrix(counts(object))) / 
                            unname(sizeFactors(object))) + 1))
    sizeFactors(object) <- NULL
    library_sizes <- unname(colSums(as.matrix(counts(object))))
    expect_equal(unname(sizeFactors(log_normalize(object))), 
                 library_sizes / mean(library_sizes))
    counts(object)[, 1] <- 0
    expect_error(log_normalize(object), "should be positive")
})

test_that("sce_calcn counts cells and replaces earlier metrics", {
    object <- sce_calcn(small_example_dataset)
    main <- as.matrix(counts(object))
    spikes <- as.matrix(counts(altExp(object)))
    expect_equal(object$nCount_gene, unname(colSums(main)))
    expect_equal(object$nFeature_gene, unname(colSums(main > 0)))
    expect_equal(object$altexps_Spikes_percent, 
                 unname(100 * colSums(spikes) / 
                            (colSums(main) + colSums(spikes))))

    counts(object)[seq(500), ] <- 0
    object <- sce_calcn(object)
    expect_false(anyDuplicated(names(colData(object))) > 0)
    expect_equal(object$nCount_gene, unname(colSums(main[-seq(500), ])))
})

test_that("variable features are ordered and limited to a proportion", {
    features <- get_variable_features(small_example_dataset)
    expect_true(all(features %in% rownames(small_example_dataset)))
    expect_false(anyDuplicated(features) > 0)
    expect_identical(find_variable_features(small_example_dataset, prop = 0.1),
                     head(features, round(0.1 * length(features))))
    
    spiked <- small_example_dataset
    logcounts(spiked)[7, ] <- rep(c(0, 15), length.out = ncol(spiked))
    expect_identical(get_variable_features(spiked)[1], rownames(spiked)[7])
})
