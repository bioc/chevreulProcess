test_that("fold changes compare cluster1 with cluster2 in either order", {
    data("small_example_dataset")
    clusters <- small_example_dataset$gene_snn_res.1
    expression <- as.matrix(logcounts(small_example_dataset))
    difference <- rowMeans(expression[, clusters == 3]) - 
        rowMeans(expression[, clusters == 2])

    forward <- sce_de(small_example_dataset, 3, 2, resolution = 1, 
                      tests = "t")$t
    reverse <- sce_de(small_example_dataset, "2", "3", resolution = 1, 
                      tests = "t")$t
    expect_equal(forward$avg_log2FC, unname(difference[forward$symbol]))
    expect_equal(reverse$avg_log2FC, unname(-difference[reverse$symbol]))
    expect_equal(forward$p_val, reverse$p_val)
})
