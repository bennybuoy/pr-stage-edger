library(edgeR)

# Regression test: predFC.DGEList() should honor y$weights when weights=NULL,
# matching glmFit.DGEList(), glmQLFit.DGEList(), aveLogCPM.DGEList(), etc.

set.seed(42)
ngenes <- 100L
nsamp <- 20L
counts <- matrix(rnbinom(ngenes * nsamp, mu = 500, size = 20), ngenes, nsamp)
rownames(counts) <- paste0("G", seq_len(ngenes))
counts[1, 1] <- 500000L

group <- factor(rep(c("A", "B"), each = 10L))
design <- model.matrix(~ group)

y <- DGEList(counts = counts, group = group)
y <- normLibSizes(y)
y_rob <- estimateGLMRobustDisp(y, design)
stopifnot(!is.null(y_rob$weights))
stopifnot(y_rob$weights[1, 1] < 0.05)

# 1. predFC(y_rob, design) must match explicit weights=y_rob$weights
p_implicit <- predFC(y_rob, design)
p_explicit <- predFC(y_rob, design, weights = y_rob$weights)
stopifnot(max(abs(p_implicit - p_explicit)) < 1e-12)

# 2. Must agree with glmFit(y_rob, design, prior.count=0.125) on log2 scale
g_rob <- glmFit(y_rob, design, prior.count = 0.125)
stopifnot(max(abs(p_implicit - g_rob$coefficients / log(2))) < 1e-10)
stopifnot(abs(p_implicit[1, 2]) < 1.0)

# 3. Explicit user weights override y$weights
ones <- matrix(1, nrow(y_rob), ncol(y_rob))
p_unweighted <- predFC(y_rob, design, weights = ones)
stopifnot(abs(p_unweighted[1, 2]) > 4.0)

# 4. DGEList without $weights behaves identically
y_nowt <- estimateDisp(y, design)
stopifnot(is.null(y_nowt$weights))
p_nowt <- predFC(y_nowt, design)
stopifnot(all(is.finite(p_nowt)))
