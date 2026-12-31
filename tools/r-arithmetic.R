# Author: Dr Suman Khanal
# Writes t/r-arithmetic.tsv: element-wise operators and summaries computed by R.
# Usage (from the project root): Rscript tools/r-arithmetic.R
fmt <- function(v) paste(vapply(as.numeric(v), function(z)
    if (is.na(z) && !is.nan(z)) "NA" else if (is.nan(z)) "NaN"
    else if (z == 0 && 1 / z < 0) "-0" else sprintf("%.17g", z), ""), collapse = ",")
out <- character()
add <- function(fn, x, y, value)
    out <<- c(out, paste(fn, fmt(x), fmt(y), fmt(value), sep = "\t"))

s <- c(0, -0, 1, -1, 2, -2, 0.5, -0.5, 3, -7, 0.1, 1/3, 1e16, 1e308, -1e308,
       5e-324, 1e-300, Inf, -Inf, NaN, NA)
x <- rep(s, each = length(s)); y <- rep(s, times = length(s))
ops <- list("+" = `+`, "-" = `-`, "*" = `*`, "/" = `/`, "**" = `^`, "%" = `%%`,
            "<" = `<`, "<=" = `<=`, ">" = `>`, ">=" = `>=`, "==" = `==`,
            "!=" = `!=`, "&" = `&`, "|" = `|`)
for (op in names(ops)) {
    keep <- rep(TRUE, length(x))
    # When the quotient exceeds 2^53, R warns that %% has lost all accuracy;
    # t/11-regressions.rakutest checks the exact remainder instead.
    if (op == "%") keep <- is.na(x / y) | is.infinite(x) | y %in% 0 | abs(x / y) < 2^53
    # A remainder that rounds to the divisor itself is also left to that file.
    if (op == "%") keep <- keep &
        !(is.finite(x) & is.finite(y) & x != 0 & sign(x) != sign(y) & x + y == y) %in% TRUE
    add(op, x[keep], y[keep], suppressWarnings(ops[[op]](x[keep], y[keep])))
}

vectors <- list(
    c(9, 20, NaN, 3, 7, NA, 8), c(9, 20, 3, 7, 8), c(1e16, 1, 1, 1, 1),
    c(1e308, 1e308, -1e308), c(1e308, 10, 0.1), c(1e-300, 1e-300, 1e300),
    c(1, -1, 2) * 1e-320, c(1e15 + 1, 1e15 + 2, 1e15 + 4), c(0.1, 0.2, 0.3, 0.4),
    c(1, Inf, 2), c(-Inf, 1, Inf), c(Inf, Inf), c(1, NA, NaN, 2), c(NaN, 1),
    c(5, 5, 5), c(2), numeric(0), c(1e200, 2e200, 4e200), c(-3, -1, 0, 4, 10))
quietly <- function(f, v) suppressWarnings(f(v))
unary <- list(
    sum = sum, mean = mean, min = min, max = max, median = median, var = var,
    sd = sd, cumsum = cumsum, cumprod = cumprod, diff = diff,
    quantile = function(v) if (anyNA(v)) rep(NA, 5) else quantile(v, names = FALSE),
    fivenum = function(v) if (length(v)) fivenum(v) else rep(NA, 5))
for (fn in names(unary)) for (v in vectors) {
    # Missing-value propagation in quantile is this module's own rule.
    if (fn %in% c("quantile", "fivenum") && anyNA(v)) next
    # R's var, sd and fivenum lose accuracy or overflow for extreme magnitudes;
    # t/12-arithmetic.rakutest checks those against exact values instead.
    size <- max(0, abs(v), na.rm = TRUE)
    if (fn %in% c("var", "sd") && (size >= 1e15 || (size > 0 && size < 1e-150))) next
    if (fn == "fivenum" && size >= 1e308) next
    add(fn, v, numeric(0), quietly(unary[[fn]], v))
}
pairs <- list(
    list(c(1, 2, 3, 4), c(2, 4, 5, 9)), list(c(1e15 + 1, 1e15 + 2, 1e15 + 4), c(1, 2, 4)),
    list(c(1e200, 2e200, 4e200), c(1, 3, 2)), list(c(1e-200, 2e-200, 4e-200), c(1, 3, 2)),
    list(c(1, 2, 2, 3, 3, 3), c(6, 5, 5, 4, 1, 1)))
for (p in pairs) for (m in c("pearson", "spearman", "kendall")) {
    # R's pearson is inaccurate for a tiny spread around a large value; see
    # t/13-accuracy.rakutest for that case.
    if (m == "pearson" && min(p[[1]]) >= 1e15 && max(p[[1]]) < 1e16) next
    add(paste0("cor.", m), p[[1]], p[[2]], suppressWarnings(cor(p[[1]], p[[2]], method = m)))
}
writeLines(c(paste0("# ", R.version.string), out), "t/r-arithmetic.tsv")
