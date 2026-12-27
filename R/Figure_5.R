# Figure 5 | Tumor category, knowledge domain and consensus difficulty
# Run from the repository root with Rscript --vanilla run.R 5.
# Input checks, version labels and file paths are handled by run.R and R/study.R.
render_figure <- function(study, out, font, use_quartz) {
  outdir <- out
  key <- study$models
  code <- sprintf("M%02d", seq_along(key))
  types <- c("Biology", "Evidence", "Management", "Staging", "Technique", "Toxicity")
  # Set the panel row order explicitly to resolve the two categories tied at 49 questions.
  site_labels <- utils::read.csv(text = "group,short
Head and Neck Cancer,Head and neck
Thoracic Cancer,Thoracic
Male Genitourinary Cancers,Male genitourinary
Breast Cancer,Breast
Pediatric Non-CNS Tumors,Pediatric non-CNS
Gynecological Cancers,Gynecologic
Central Nervous System Tumors: Adult and Pediatric,CNS
Heme Malignancies,Hematologic
Skin Cancer and Uveal Melanoma,Skin and uveal
Upper Gastrointestinal Cancers,Upper GI
Lower Gastrointestinal Cancers,Lower GI
Benign and Metastatic Disease,Benign / metastatic
Soft Tissue Sarcomas and Bone Tumors,Soft tissue and bone
Cancers of the Urinary System,Urinary system", stringsAsFactors = FALSE)
  sites <- site_labels$group
  z <- study$master
  stopifnot(all(z$tumor_category %in% sites), all(z$knowledge %in% types))
  z <- z[z$test_condition == "No instruction", ]
  d <- data.frame(item_id = z$item_id, model = z$model_version, question_only = z$answer_match,
                  family = ifelse(z$model_name == "ChatGPT", "GPT", z$model_name),
                  site = z$tumor_category, domain = z$knowledge, stringsAsFactors = FALSE)
  ids <- sort(unique(d$item_id))
  n <- length(ids)
  M <- length(key)
  stopifnot(n == 1175L, M == 10L, nrow(d) == n * M,
            nrow(unique(d[c("model", "family")])) == M, length(unique(d$family)) == 6L,
            setequal(d$site, sites), setequal(d$domain, types))
  mat <- matrix(d$question_only[order(match(d$model, key), d$item_id)],
                nrow = n, dimnames = list(ids, key))
  info <- d[match(ids, d$item_id), c("item_id", "site", "domain")]
  message(sprintf("Validated %s responses. No instruction: %d/%d correct.",
                  format(3L * nrow(d), big.mark = ","), sum(mat), length(mat)))

  table_dir <- file.path(outdir, "tables")
  if (!dir.exists(table_dir) && !dir.create(table_dir, recursive = TRUE)) {
    stop("Cannot create output directory: ", table_dir, call. = FALSE)
  }
  save_table <- function(x, file, ...) {
    target <- file.path(table_dir, file)
    utils::write.csv(x, target, ...)
  }

  # 2. Tumor categories and knowledge domains (5a-c)
  # Two-sided Wilson intervals without continuity correction. Each row
  # of the matrix has one denominator shared by all ten model columns.
  wilson <- function(hits, size) {
    stopifnot(length(size) == nrow(hits), all(size > 0), all(hits >= 0 & hits <= size))
    z <- qnorm(0.975)
    p <- hits/size
    mid <- (p + z^2/(2 * size))/(1 + z^2/size)
    half <- z * sqrt(p * (1 - p)/size + z^2/(4 * size^2))/(1 + z^2/size)
    list(p = p, lo = pmax(mid - half, 0), hi = pmin(mid + half, 1))
  }
  aggregate_group <- function(v, levels, name) {
    hits <- t(sapply(levels, function(k) colSums(mat[v == k, , drop = FALSE])))
    count <- as.numeric(table(factor(v, levels = levels)))
    N <- nrow(mat)
    stopifnot(sum(count) == N, all(colSums(hits) == colSums(mat)))
    g <- wilson(hits, count)
    A <- 100 * hits/count
    delta <- sweep(A, 2, 100 * colMeans(mat))
    # With fixed subgroup sizes, p_group - p_all = w*(p_group - p_rest).  Apply Newcombe's hybrid score
    # method to the two disjoint sets of items.
    remaining <- N - count
    other <- matrix(rep(colSums(mat), each = length(count)), nrow = length(count)) - hits
    rest <- wilson(other, remaining)
    w <- remaining/N
    stopifnot(max(abs(delta - 100 * w * (g$p - rest$p))) < 1e-10)
    dlo <- delta - 100 * w * sqrt((g$p - g$lo)^2 + (rest$hi - rest$p)^2)
    dhi <- delta + 100 * w * sqrt((g$hi - g$p)^2 + (rest$p - rest$lo)^2)
    stopifnot(all(100 * g$lo <= A & A <= 100 * g$hi), all(dlo <= delta & delta <= dhi))
    out <- data.frame(group = levels, n = count, model = rep(key, each = length(count)), code = rep(code,
      each = length(count)), correct = c(hits), accuracy_pct = c(A), lower95 = c(100 * g$lo), upper95 = c(100 *
      g$hi), overall_accuracy_pct = rep(100 * colMeans(mat), each = length(count)), difference_pp = c(delta),
      difference_lower95_pp = c(dlo), difference_upper95_pp = c(dhi))
    save_table(out, paste0(name, "_by_model.csv"), row.names = FALSE)
    list(acc = A, lower = 100 * g$lo, upper = 100 * g$hi, delta = delta, dlo = dlo, dhi = dhi, n = count)
  }
  site <- aggregate_group(info$site, sites, "site")
  tumor <- data.frame(category = sites, n = site$n, correct = round(rowSums(site$acc * site$n/100)), total = M *
    site$n, mean_pct = rowMeans(site$acc))
  stopifnot(max(abs(tumor$correct/tumor$total * 100 - tumor$mean_pct)) < 1e-10)
  save_table(tumor, "tumor_means.csv", row.names = FALSE)
  # The four cells marked and reported underneath panel 5b.
  refs <- cbind(
    match(c("CNS", "Breast", "Urinary system", "Urinary system"), site_labels$short),
    match(c("M09", "M09", "M01", "M05"), code)
  )
  stopifnot(!anyNA(refs))

  know <- aggregate_group(info$domain, types, "domain")
  domain <- data.frame(
    domain = types, n = know$n, mean_pct = rowMeans(know$acc), median_pct = apply(know$acc, 1, median),
    q25 = apply(know$acc, 1, quantile, 0.25), q75 = apply(know$acc, 1, quantile, 0.75),
    minimum = apply(know$acc, 1, min), maximum = apply(know$acc, 1, max)
  )
  domain$iqr_pp <- domain$q75 - domain$q25
  save_table(domain, "domain_summary.csv", row.names = FALSE)

  # 3. Consensus difficulty and leave-one-model-out analysis (5d-f)
  # Classify each question by the number of models that answered incorrectly.
  errors <- M - rowSums(mat)
  bands <- function(misses) {
    list(Easy = misses <= 1, Intermediate = misses >= 2 & misses <= 3, Difficult = misses >= 4)
  }
  gr <- bands(errors)
  size <- sapply(gr, sum)
  stopifnot(sum(size) == n, all(Reduce("+", gr) == 1))
  table1 <- data.frame(group = names(gr), correct_of_10 = c("9-10", "7-8", "0-6"), incorrect_of_10 = c("0-1",
    "2-3", "4-10"), n = size, pct = 100 * size/n)
  save_table(table1, "Table_1.csv", row.names = FALSE)
  assignment <- names(gr)[1L + (errors >= 2) + (errors >= 4)]
  save_table(data.frame(item_id = ids, correct = M - errors, incorrect = errors, group = assignment), "question_groups.csv",
    row.names = FALSE)
  # Distribution of unique questions by the count of models answering incorrectly.
  fcount <- tabulate(errors[gr$Difficult] - 3L, nbins = M - 3L)
  fdat <- data.frame(models_incorrect = 4:M, n = fcount, percent = 100 * fcount/size[[3]])
  stopifnot(sum(fdat$n) == size[[3]], all.equal(sum(fdat$percent), 100) == TRUE)
  save_table(fdat, "panel_f.csv", row.names = FALSE)
  # Supplement: the target model does not contribute to its own strata.
  other_errors <- (M - 1) - (rowSums(mat) - mat)
  for (j in 1:M) stopifnot(all(other_errors[, j] == rowSums(1 - mat[, -j])))
  summ <- function(g) {
    out <- data.frame(code = code, model = key)
    for (k in names(g)) {
      mask <- g[[k]]
      if (is.null(dim(mask)))
        mask <- matrix(mask, n, M)
      N <- colSums(mask)
      hits <- colSums(mask * mat)
      p <- hits/N
      z <- qnorm(0.975)
      mid <- (p + z^2/(2 * N))/(1 + z^2/N)
      half <- z * sqrt(p * (1 - p)/N + z^2/(4 * N^2))/(1 + z^2/N)
      tmp <- data.frame(n = N, correct = hits, pct = 100 * p, lower = pmax(0, 100 * (mid - half)), upper = pmin(100,
        100 * (mid + half)))
      names(tmp) <- paste0(k, "_", names(tmp))
      out <- cbind(out, tmp)
    }
    out$decline_pp <- out$Easy_pct - out$Difficult_pct
    stopifnot(all(out$Easy_n + out$Intermediate_n + out$Difficult_n == n), all(out$Easy_correct + out$Intermediate_correct +
      out$Difficult_correct == colSums(mat)))
    out
  }
  tab <- summ(gr)
  loo <- summ(bands(other_errors))
  save_table(tab, "panels_de.csv", row.names = FALSE)
  save_table(loo, "sensitivity_leave_one_model_out.csv", row.names = FALSE)

  rate_cols <- paste0(names(size), "_pct")
  means_d <- colMeans(tab[rate_cols])
  share_d <- 100 * size/n
  drop_stats <- function(tt) {
    c(mean_pp = mean(tt$decline_pp), min_pp = min(tt$decline_pp), max_pp = max(tt$decline_pp),
      decreasing = sum(tt$Easy_pct > tt$Intermediate_pct & tt$Intermediate_pct > tt$Difficult_pct))
  }
  drops_e <- rbind(Full = drop_stats(tab), Leave_one_out = drop_stats(loo))
  n46 <- sum(fdat$n[fdat$models_incorrect %in% 4:6])
  share46 <- 100 * n46/size[["Difficult"]]
  stopifnot(sum(size) == n, sum(fdat$n) == size[["Difficult"]], identical(tab$code, loo$code),
            all(drops_e[, "decreasing"] == nrow(tab)))

  save_table(drops_e, "decline_summary.csv")
  save_table(data.frame(group = names(size), n = size, share_pct = share_d, mean_pct = means_d), "difficulty_means.csv",
    row.names = FALSE)
  save_table(data.frame(models_incorrect = "4-6", n = n46, percent = share46), "panel_f_subtotal.csv", row.names = FALSE)

  # 4. Shared tests for 5a and 5c, using the Laplace approximation (nAGQ = 1)
  figure5_tests <- function(d) {
    # Locale-independent factor levels keep the model matrices in a fixed order.
    ordered_labels <- function(v) factor(v, levels = sort(unique(v), method = "radix"))
    x <- with(d, data.frame(
      y = question_only, qid = factor(item_id), model = ordered_labels(model),
      site = ordered_labels(site), domain = ordered_labels(domain)
    ))
    x <- x[order(x$qid, x$model), ]
    N <- nlevels(x$qid)
    M <- nlevels(x$model)
    G <- nlevels(x$site)
    stopifnot(N == 1175L, M == 10L, G == 14L, nlevels(x$domain) == 6L, all(x$y %in% 0:1), nrow(x) == N *
      M, all(table(x$qid, x$model) == 1L), nrow(unique(x[c("qid", "site", "domain")])) == N)
    # One block per model, ranking its six domain-specific accuracies.
    fr <- friedman.test(with(x, tapply(y, list(model, domain), mean)))
    fit <- function(f) {
      control <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
      m <- lme4::glmer(f, data = x, family = binomial(), nAGQ = 1L, control = control)
      stopifnot(m@optinfo$conv$opt == 0, is.null(m@optinfo$conv$lme4$messages))
      logLik(m)
    }
    prev <- options(contrasts = c("contr.sum", "contr.poly"))
    on.exit(options(prev), add = TRUE)
    base <- fit(y ~ model + (1 | qid))
    dom <- fit(y ~ model + domain + (1 | qid))
    site0 <- fit(y ~ model + site + (1 | qid))

    # One model-by-category logit per cell equals model * site.  Optimize the full likelihood with an
    # analytic score, then check its deviance against lme4 at the optimum. This avoids a 141-parameter
    # refit.
    x$cell <- interaction(x$site, x$model, drop = TRUE)
    X <- model.matrix(~model * site, x)
    Z <- model.matrix(~0 + cell, x)
    stopifnot(ncol(Z) == G * M, qr(X)$rank == G * M, qr(cbind(X, Z))$rank == G * M)
    mat <- matrix(x$y, N, M, byrow = TRUE)
    g <- as.integer(x$site[!duplicated(x$qid)])
    laplace <- function(par) {
      tau <- exp(-2 * par[1])
      eta <- matrix(par[-1], G, M)[g, , drop = FALSE]
      b <- numeric(N)
      for (i in seq_len(50L)) {
        p <- plogis(eta + b)
        v <- p * (1 - p)
        h <- rowSums(v) + tau
        step <- (rowSums(mat - p) - tau * b)/h
        if (max(abs(step)) < 1e-11)
          break
        b <- b + pmax(-2, pmin(2, step))
      }
      stopifnot(max(abs(step)) < 1e-11)
      ll <- sum(mat * (eta + b) - log1p(exp(eta + b))) - sum(tau * b * b + log(h/tau))/2
      third <- v * (1 - 2 * p)
      ratio <- rowSums(third)/h
      score <- mat - p - (third - v * ratio)/(2 * h)
      sd_score <- sum(tau * b * b - (h - tau)/h - ratio * tau * b/h)
      list(value = -ll, gradient = -c(sd_score, rowsum(score, g, reorder = TRUE)))
    }
    init <- c(log(1.5), 1.3 * qlogis(with(x, tapply(y, list(site, model), mean))))
    full <- optim(init, function(a) laplace(a)$value, function(a) laplace(a)$gradient, method = "L-BFGS-B",
      lower = c(-4, rep(-Inf, G * M)), upper = c(3, rep(Inf, G * M)), control = list(factr = 10, pgtol = 1e-07,
        maxit = 1000, lmm = 25))
    stopifnot(full$convergence == 0, max(abs(laplace(full$par)$gradient)) < 0.001)
    devfn <- lme4::glmer(y ~ 0 + cell + (1 | qid), data = x, family = binomial(), nAGQ = 1L, devFunOnly = TRUE,
      control = lme4::glmerControl(nAGQ0initStep = FALSE))
    dev <- devfn(c(exp(full$par[1]), full$par[-1]))
    stopifnot(abs(dev - 2 * full$value) < 0.001)
    chisq <- c(-2 * as.numeric(site0) - dev, as.numeric(fr$statistic), 2 * (as.numeric(dom) - as.numeric(base)))
    df <- c(length(full$par) - attr(site0, "df"), as.numeric(fr$parameter), attr(dom, "df") - attr(base,
      "df"))
    p <- pchisq(chisq, df, lower.tail = FALSE)
    stopifnot(all(df == c(117, 5, 5)), abs(p[2] - fr$p.value) < 1e-12)
    data.frame(test = c("interaction", "friedman", "domain"), chisq = chisq, df = df, p = p)
  }

  message("Fitting mixed-effects models and running the Friedman test ...")
  tests <- figure5_tests(d)
  save_table(tests, "inference.csv", row.names = FALSE)

  # 5. Shared colors, grid primitives and model key
  # Each heatmap uses seven color stops. Zero deviation is white.
  colorset <- function(name, acc, dev, series) {
    hex <- function(x) paste0("#", strsplit(x, " ", fixed = TRUE)[[1]])
    list(name = name, acc = hex(acc), dev = hex(dev), series = hex(series))
  }
  # series: Easy, Intermediate, Difficult, row shading, Difficult numbers, f bars, connectors
  paletteData <- colorset(
    "Indigo and berry",
    acc = "FFFFFF F5F8FF E9F0FA D7E4F5 B0CDF0 6B9BDB 173F7E",
    dev = "254575 5F9BD5 C7E4F9 FFFFFF FBD7D6 E67A7D 9D213C",
    series = "244D91 6B798B 824678 F0F4FA 763867 824678 8898B2"
  )
  paper <- "#FFFFFF"
  ink <- "black"
  muted <- "#2E3E4C"
  gridcol <- "#D6DFE2"
  accPal <- colorRampPalette(paletteData$acc)(501)
  devPal <- colorRampPalette(paletteData$dev)(501)
  contrast <- function(hex) {
    rgb <- col2rgb(hex)/255
    rgb <- ifelse(rgb <= 0.04045, rgb/12.92, ((rgb + 0.055)/1.055)^2.4)
    lum <- drop(c(0.2126, 0.7152, 0.0722) %*% rgb)
    ifelse(lum < 0.179, "white", "black")
  }
  xm <- function(x) grid::unit(x, "mm")
  ym <- function(y) grid::unit(H - y, "mm")
  textAt <- function(x, y, label, size = 7, align = "centre", col = ink, bold = FALSE, rot = 0) {
    grid::grid.text(label, xm(x), ym(y), just = c(align, "centre"), rot = rot, gp = grid::gpar(fontfamily = font,
      fontsize = size, col = col, fontface = if (bold)
        "bold" else "plain"))
  }
  seg <- function(x, y, a, b, col = ink, lw = 1, lt = 1) grid::grid.segments(xm(x), ym(y), xm(a), ym(b),
    gp = grid::gpar(col = col, lwd = lw, lineend = "butt", lty = lt))
  rect <- function(x, y, w, h, fill, edge = NA, lw = 0.7) grid::grid.rect(xm(x), ym(y), xm(w), xm(h), gp = grid::gpar(fill = fill,
    col = edge, lwd = lw))
  point <- function(x, y, shape = 21, fill = "#287973", size = 2.22, edge = "white", lw = 0.7) {
    grid::grid.points(xm(x), ym(y), pch = shape, size = xm(size), gp = grid::gpar(col = edge, fill = fill,
      lwd = lw))
  }
  headPanel <- function(x, y, letter, label, sz = 8.2) {
    textAt(x, y, letter, 10, "left", ink, TRUE)
    textAt(x + 5.2, y, label, sz, "left", ink, TRUE)
  }
  scaleBar <- function(x, y, w, pal, labels) {
    ns <- 101
    rect(x + seq(0, w, length.out = ns), y, w/ns + 0.06, 2.1, pal[seq(1, 501, 5)])
    textAt(x + seq(0, w, length.out = length(labels)), y + 2.8, labels, 5.9)
  }
  # Dot = unrounded estimate. End caps = lower and upper confidence limits.
  intervalMark <- function(xlo, xmid, xhi, y, fg, magnify = 1) {
    cap <- 0.23 * magnify
    seg(xlo, y, xhi, y, fg, 0.58 * magnify)
    seg(xlo, y - cap, xlo, y + cap, fg, 0.45 * magnify)
    seg(xhi, y - cap, xhi, y + cap, fg, 0.45 * magnify)
    grid::grid.circle(xm(xmid), ym(y), r = xm(0.166 * magnify), gp = grid::gpar(fill = fg, col = NA))
  }
  # Keep model identities consistent across panels by color and position.
  modelCols <- c(M01 = "#175997", M02 = "#E18125", M03 = "#008978", M04 = "#9B519B", M05 = "#C8384D", M06 = "#47A3CB",
    M07 = "#888F1D", M08 = "#574091", M09 = "#C17B94", M10 = "#344851")
  stopifnot(identical(names(modelCols), code), !anyDuplicated(modelCols), identical(colnames(know$acc), key))
  save_table(data.frame(ID = code, model = key, hex = unname(modelCols)), "model_colors.csv", row.names = FALSE)
  # Linked endpoints in e and unique-question counts in f.
  easy <- paletteData$series[1]
  medium <- paletteData$series[2]
  hard <- paletteData$series[3]
  stripe <- paletteData$series[4]
  legendDot <- function(x, y, j, label, fs = 6.9) {
    col <- c(easy, medium, hard)[j]
    point(x, y, c(21, 22, 24)[j], if (j == 1)
      paper else col, 2.4, col, 1.1)
    textAt(x + 2.3, y, label, fs, "left", ink, TRUE)
  }
  axisRow <- function(x1, x2, top, bot, breaks, sz = 6.3) {
    x <- x1 + (x2 - x1) * breaks/max(breaks)
    seg(x, top, x, bot, gridcol, 0.65)
    seg(x1, bot, x2, bot, muted, 0.96)
    seg(x, bot, x, bot + 0.7, muted, 0.75)
    textAt(x, bot + 2.48, breaks, sz)
  }
  modelsAt <- function(y, fs) {
    rect(4.15, y, 1.08, 2.38, modelCols)
    textAt(5.46, y, code, fs - 0.35, "left", muted, TRUE)
    textAt(11.15, y, key, fs, "left")
  }

  # Format only for display. All summaries use the original ratios.
  fmt <- function(v) {
    t <- sign(v) * floor(abs(v) * 100 + 0.5 + 1e-09)/100
    sub("^-", "\u2212", sprintf("%.2f", ifelse(t == 0, 0, t)))
  }
  signed <- function(v) paste0(ifelse(v > 0 & fmt(v) != "0.00", "+", ""), fmt(v))
  pct <- function(v) paste0(fmt(v), "%")
  span <- function(v) paste(fmt(min(v)), fmt(max(v)), sep = "\u2013")
  navy <- "#182D40"
  blue <- "#194D83"
  pale <- "#EDF3FA"
  rule <- "#BECCDB"
  modelKey <- function() {
    textAt(3.6, 3.55, "Overall accuracy without instructions", 7.05, "left", navy, TRUE)
    textAt(179.4, 3.55, sprintf("%s questions     \u00b7     %d models     \u00b7     %d tumor categories     \u00b7     %d knowledge domains",
      format(n, big.mark = ","), M, length(sites), length(types)), 6.35, "right", muted)
    step <- 35.57
    x <- 3.6 + rep(0:4, 2) * step
    y <- rep(c(7.42, 11.15), each = 5)
    rect(x + 0.55, y, 1.1, 2.32, modelCols)
    textAt(x + 1.8, y, code, 6.05, "left", navy, TRUE)
    textAt(x + 6.86, y, key, 5.98, "left", ink)
    textAt(x + 33.5, y, pct(100 * colMeans(mat)), 5.98, "right", blue, TRUE)
    seg(3.6, 13.45, 179.4, 13.45, rule, 0.7)
  }

  testText <- function(which) {
    v <- tests[tests$test == which, ]
    paste0("\u03c7\u00b2 = ", fmt(v$chisq), ", df = ", v$df, ", P ", if (v$p < 0.001)
      "< 0.001" else sprintf("= %.3f", v$p))
  }

  # 6. The two heatmaps share their grid but have different scales and footnotes.
  tile_panel <- function(letter, top = 16.8) {
    accuracy <- letter == "a"
    dy <- 7.62
    y0 <- top + 9.85
    y <- y0 + dy * ((1:14) - 0.5)
    last <- y0 + 14 * dy
    textAt(3.6, top + 8.02, "Tumor category", 6.2, "left", navy, TRUE)
    textAt(28.15, top + 8.02, "n", 6.25, "right", navy, TRUE)
    textAt(3.6, y, site_labels$short, 5.92, "left")
    textAt(28.15, y, site$n, 5.96, "right", muted)
    left <- 3.6
    x0 <- 29.2
    end <- if (accuracy)
      164.8 else 179.4
    dx <- (end - x0)/10
    x <- x0 + ((1:10) - 0.5) * dx
    if (accuracy) {
      headPanel(left, top, "a", "Accuracy by tumor category (%)", 8.05)
      scaleBar(end - 24, top - 0.12, 24, accPal, c("0", "50", "100"))
      legend <- "95% Wilson CI on a 0\u2013100% scale"
      val <- c(site$acc)
      lo <- c(site$lower)
      hi <- c(site$upper)
      limits <- c(0, 100)
      fill <- accPal[1 + round(val * 5)]
      # The mean and its underlying numerator/denominator are computed separately.
      w <- 179.4 - end - 0.52
      xc <- end + 0.52 + w/2
      textAt(xc, top + 5.55, "Mean (%)", 6.27, "centre", blue, TRUE)
      textAt(xc, top + 8.02, "Correct/total", 5.12, "centre", muted)
      rect(xc, y, w, dy, "#E5EFF9", paper, 0.68)
      textAt(xc, y - dy * 0.232, fmt(tumor$mean_pct), 7, "centre", blue, TRUE)
      textAt(xc, y + dy * 0.265, paste0(tumor$correct, "/", tumor$total), 6, "centre", navy)
    } else {
      headPanel(left, top, "b", "Within-model deviation (pp)", 7.85)
      scaleBar(end - 23.3, top - 0.12, 21.2, devPal, c("\u221240", "0", "+40"))
      legend <- "95% CI on a \u221250 to +50 pp scale"
      val <- c(site$delta)
      lo <- c(site$dlo)
      hi <- c(site$dhi)
      limits <- c(-50, 50)
      stopifnot(max(abs(val)) <= 40)
      fill <- devPal[1 + round((val + 40) * 500/80)]
    }
    intervalMark(left + 5.3, left + 7.55, left + 9.8, top + 3.58, muted, 1.55)
    textAt(left + 11.3, top + 3.58, legend, 6.03, "left", muted)
    textAt(90, top + 1.7, if (accuracy)
      "Accuracy and 95% CI" else "Category minus overall accuracy", 6.6, "centre", muted)
    xx <- rep(x, each = 14)
    yy <- rep(y, 10)
    fg <- contrast(fill)
    rect(x, top + 5.79, dx * 0.74, 0.59, modelCols)
    textAt(x, top + 8.02, code, 6.18, "centre", navy, TRUE)
    rect(xx, yy, dx, dy, fill, "white", 0.7)
    if (!accuracy) {
      keep <- (refs[, 2] - 1) * 14 + refs[, 1]
      rect(xx[keep], yy[keep], dx - 0.37, dy - 0.37, NA, "#263A51", 0.8)
    }
    textAt(xx, yy - 2.13, if (accuracy)
      fmt(val) else signed(val), 6.78, "centre", fg)
    textAt(xx, yy + 0.49, paste0("[", fmt(lo), ", ", fmt(hi), "]"), 5.53, "centre", fg)
    stopifnot(all(lo >= limits[1]), all(hi <= limits[2]))
    rail <- ifelse(fg == "white", "#FFFFFF55", "#162F4B3C")
    to_x <- function(value) xx + (dx - 1) * (value - mean(limits))/diff(limits)
    ybar <- yy + 2.54
    seg(xx - (dx - 1)/2, ybar, xx + (dx - 1)/2, ybar, rail, 0.4)
    if (!accuracy)
      seg(xx, ybar - 0.34, xx, ybar + 0.34, "#627385AA", 0.43)
    intervalMark(to_x(lo), to_x(val), to_x(hi), ybar, fg, 1.45)
    a <- last + 2.69
    b <- last + 5.96
    if (accuracy) {
      textAt(3.6, a, "Model \u00d7 tumor category interaction", 6.12, "left", navy, TRUE)
      textAt(3.6, b, testText("interaction"), 6.09, "left")
      textAt(88, a, "Mean accuracy across the 10 models", 6.4, "left", navy, TRUE)
      textAt(88, b, "Correct responses divided by all responses in the category", 6.3, "left")
    } else {
      textAt(left, a, "Deviation", 5.98, "left", navy, TRUE)
      textAt(left, b, "(95% CI), pp", 5.98, "left", muted)
      x <- left + 15.6 + (179.4 - left - 15.6) * ((1:4) - 0.5)/4
      textAt(x, a, paste(code[refs[, 2]], "\u00b7", c("CNS", "Breast", "Urinary system", "Urinary system")),
        6.03, "centre", navy, TRUE)
      textAt(x, b, paste0(signed(site$delta[refs]), " (", fmt(site$dlo[refs]), " to ", fmt(site$dhi[refs]),
        ")"), 5.87)
    }
  }

  # 7. Domain distributions (5c), accuracy (5d), decline (5e) and error counts (5f)
  domains <- function(top = 17.5, compact = FALSE) {
    fs <- if (compact) 6.38 else 7.15
    headPanel(3.6, top, "c", "Accuracy by knowledge domain", 8.06)
    dark <- "#293943"
    boxfill <- "#E0E7EB"
    rect(89.9, top, 4, 2.35, boxfill, dark)
    seg(87.9, top, 91.9, top, dark, 1.4)
    textAt(93, top, "IQR and median", fs, "left")
    point(119.5, top, 23, paper, 2.8, dark, 1.25)
    textAt(121.8, top, "Mean", fs, "left")
    seg(136.9, top, 142, top, dark, 1.1)
    seg(c(136.9, 142), top - 0.62, c(136.9, 142), top + 0.62, dark, 0.94)
    textAt(143.6, top, "Minimum to maximum", fs, "left")
    textAt(3.6, top + 4.16, "Friedman test", fs, "left", navy, TRUE)
    textAt(if (compact) 21.6 else 23.5, top + 4.16, testText("friedman"), fs, "left")
    textAt(179.4, top + 4.16, testText("domain"), fs, "right")
    textAt(if (compact) 147.85 else 143.8, top + 4.16, "Item-level mixed-effects logistic regression", fs, "right", navy, TRUE)
    x <- 32.15 + 26.76 * (0:5)
    nameY <- top + 8.51
    textAt(x, nameY, types, fs + 0.38, "centre", ink, TRUE)
    textAt(x, nameY + 3, paste0("n = ", domain$n), fs - 0.22, "centre", muted)
    hi <- nameY + 5.9
    bot <- hi + if (compact) 18.95 else 40
    y <- function(z) bot - (bot - hi) * z/100
    ticks <- seq(0, 100, 25)
    textAt(17.4, y(ticks), ticks, fs - 0.3, "right")
    textAt(6.25, (bot + hi)/2, "Accuracy (%)", fs + 0.28, rot = 90)
    for (i in 1:6) {
      v <- domain[i, ]
      left <- x[i] - 9.85
      seg(x[i] - 12.6, y(ticks), x[i] + 12.6, y(ticks), gridcol, 0.63)
      seg(left, y(v$maximum), left, y(v$minimum), dark, 1.05)
      seg(left - 1.15, y(c(v$maximum, v$minimum)), left + 1.15, y(c(v$maximum, v$minimum)), dark, 1)
      rect(left, y((v$q25 + v$q75)/2), 3.7, (bot - hi)/100 * (v$q75 - v$q25), boxfill, dark, 0.92)
      seg(left - 1.85, y(v$median_pct), left + 1.85, y(v$median_pct), dark, 1.65)
      point(left, y(v$mean_pct), 23, paper, 2.35, dark, 1.08)
      xs <- x[i] - 6.35 + 2.01 * (0:9)
      point(xs, y(know$acc[i, key]), 21, modelCols, 2.13, modelCols, 0.36)
      seg(x[i] - 12.6, y(0), x[i] + 12.6, y(0), muted, 0.88)
      textAt(xs, bot + 3.02, code, 5.06, "centre", muted, rot = 90)
    }
    textAt(17.4, bot + 3.02, "Model ID", fs - 0.62, "right", muted, TRUE)
    row_height <- if (compact) 3.24 else 4.2
    ys <- bot + 7.27 + (0:3) * row_height
    rect(91.5, ys[c(1, 3)], 175.8, row_height, stripe)
    textAt(17.4, ys, c("Mean", "Median", "IQR (pp)", "Range"), fs - 0.14, "right", navy, TRUE)
    textAt(x, ys[1], pct(domain$mean_pct), fs)
    textAt(x, ys[2], pct(domain$median_pct), fs)
    textAt(x, ys[3], fmt(domain$iqr_pp), fs)
    textAt(x, ys[4], paste0(fmt(domain$minimum), "\u2013", pct(domain$maximum)), fs - 0.08)
  }

  accuracyBands <- function(top = 6, compact = FALSE) {
    dy <- if (compact) 3.155 else 5.1
    fs <- if (compact) 6.43 else 6.97
    headPanel(3.6, top, "d", "Accuracy by consensus difficulty (%)", 8.06)
    textAt(179.4, top, paste0(format(n, big.mark = ","), " questions     \u00b7     Accuracy (95% Wilson CI)"),
      6.42, "right", muted)
    start <- top + 11.38
    rows <- start + dy * ((1:10) - 0.5)
    bottom <- start + dy * 10
    rect(91.5, rows[seq(2, 10, 2)], 175.8, dy, stripe)
    textAt(3.85, top + 4.88, "Models correct", fs - 0.09, "left", muted, TRUE)
    textAt(3.85, top + 8.54, "Questions (%)", fs - 0.09, "left", muted, TRUE)
    modelsAt(rows, fs)
    for (j in 1:3) {
      g <- names(gr)[j]
      col <- c(easy, medium, hard)[j]
      a <- 37.4 + (j - 1) * 48.1
      b <- a + 20.6
      xr <- function(x) a + (b - a) * x/100
      legendDot(a, top + 4.88, j, g, fs + 0.16)
      textAt(a + 44.9, top + 4.88, paste0(gsub("-", "\u2013", table1$correct_of_10[j]), " of ", M), fs,
        "right", navy, TRUE)
      textAt(a - 0.8, top + 8.54, paste0(size[j], " (", pct(share_d[j]), ")"), fs, "left")
      textAt(a + 44.9, top + 8.54, paste("Mean", pct(means_d[j])), fs + 0.03, "right", blue, TRUE)
      seg(a - 1.1, top + 10.38, a + 45.35, top + 10.38, rule, 0.68)
      axisRow(a, b, start, bottom, c(0, 50, 100), 5.88)
      lower <- tab[[paste0(g, "_lower")]]
      upper <- tab[[paste0(g, "_upper")]]
      l <- xr(lower)
      u <- xr(upper)
      v <- tab[[paste0(g, "_pct")]]
      seg(l, rows, u, rows, col, 1.02)
      for (q in list(l, u)) seg(q, rows - 0.61, q, rows + 0.61, col, 0.88)
      point(xr(v), rows, c(21, 22, 24)[j], if (j == 1)
        paper else col, 1.18, col, 0.7)
      textAt(b + 9.25, rows, fmt(v), fs - 0.33, "right", ink, TRUE)
      textAt(b + 10.05, rows, paste0("(", fmt(lower), "\u2013", fmt(upper), ")"), 5.79, "left", muted)
    }
  }

  declines <- function(t = 6, compact = FALSE) {
    fs <- if (compact) 6.35 else 6.75
    headPanel(3.6, t, "e", "Accuracy decline from easy to difficult", 7.99)
    y0 <- t + 9.35
    step <- if (compact) 3.1 else 4.91
    end <- y0 + 10 * step
    lineY <- y0 + step * ((1:10) - 0.5)
    rect(59.1, lineY[seq(2, 10, 2)], 111, step, stripe)
    modelsAt(lineY, fs)
    textAt(3.85, t + 6.1, "Model", fs, "left", muted, TRUE)
    legendDot(38.3, t + 6.1, 3, "Difficult (%)", fs)
    legendDot(69.7, t + 6.1, 1, "Easy (%)", fs)
    textAt(102.6, t + 3.83, "Decline (pp)", fs, "centre", navy, TRUE)
    textAt(c(96.3, 108.9), t + 7.02, c("All 10", "Other 9"), fs - 0.18, "centre", muted, TRUE)
    xa <- 38
    xb <- 80.8
    xr <- function(z) xa + (xb - xa) * z/100
    axisRow(xa, xb, y0, end, seq(0, 100, 25), 5.88)
    seg(xr(tab$Difficult_pct), lineY, xr(tab$Easy_pct), lineY, paletteData$series[7], 1.65)
    point(xr(tab$Difficult_pct), lineY, 24, hard, 2.25, hard, 0.77)
    point(xr(tab$Easy_pct), lineY, 21, paper, 2.19, easy, 1.23)
    textAt(xr(tab$Difficult_pct) - 1.76, lineY, fmt(tab$Difficult_pct), fs - 0.35, "right", paletteData$series[5])
    textAt(xr(tab$Easy_pct) + 1.65, lineY, fmt(tab$Easy_pct), fs - 0.35, "left", easy)
    textAt(96.3, lineY, fmt(tab$decline_pp), fs + 0.06, "centre", ink, TRUE)
    textAt(108.9, lineY, fmt(loo$decline_pp), fs + 0.06, "centre", blue, TRUE)
    yy <- end + c(5.94, 9.48)
    rect(59.1, yy[1], 111, 3.42, pale)
    textAt(4.05, yy, c("All 10 models", "Leave-one-model-out"), 6.1, "left", navy, TRUE)
    textAt(30.45, yy, paste("Mean", fmt(drops_e[, "mean_pp"]), "pp"), 6.05, "left", navy, TRUE)
    textAt(50.35, yy, paste("Range", c(span(tab$decline_pp), span(loo$decline_pp)), "pp"), 6.03, "left")
    textAt(114.1, yy, paste0(drops_e[, "decreasing"], "/", M, " models declined at each step"), 6.02, "right",
      muted)
  }

  wrongCounts <- function(t = 6, left = 3.6, compact = FALSE) {
    fs <- if (compact) 6.35 else 6.9
    headPanel(left, t, "f", "Errors per difficult question", 7.87)
    y0 <- t + 9.35
    end <- y0 + if (compact) 31 else 45.5
    right <- left + 61.3
    textAt(left, t + 6.1, "No. of models", fs - 0.05, "left", muted, TRUE)
    textAt(right, t + 6.1, paste0("Questions (% of ", size[3], ")"), fs - 0.05, "right", muted, TRUE)
    ys <- y0 + (end - y0) * ((1:7) - 0.5)/7
    a <- left + 10.15
    b <- left + 41.15
    maxn <- 20 * ceiling(max(fdat$n)/20)
    axisRow(a, b, y0, end, seq(0, maxn, length.out = 4), 5.88)
    seg(a, y0, a, end, muted, 0.9)
    textAt(a - 3.4, ys, fdat$models_incorrect, fs + 0.15, "right", ink, TRUE)
    width <- (b - a) * fdat$n/maxn
    rect(a + width/2, ys, width, (end - y0)/7 * 0.62, paletteData$series[6])
    textAt(right, ys, paste0(fdat$n, " (", pct(fdat$percent), ")"), fs, "right")
    # Bracket joins the first three mutually exclusive bins. No item is counted twice.
    yl <- ys[1] - (end - y0)/7 * 0.3
    yh <- ys[3] + (end - y0)/7 * 0.3
    seg(left + 1.4, yl, left + 1.4, yh, hard, 0.86)
    seg(left + 1.4, c(yl, yh), left + 2.8, c(yl, yh), hard, 0.86)
    yy <- end + c(5.94, 9.48)
    rect((left + right)/2, yy[1], right - left, 3.42, "#F6EEF5")
    textAt(left + 0.53, yy, c("4\u20136 models incorrect", "All 10 models incorrect"), 6.1, "left", navy,
      TRUE)
    allwrong <- fdat[fdat$models_incorrect == M, ]
    textAt(right - 0.25, yy, paste0(c(n46, allwrong$n), " (", pct(c(share46, allwrong$percent)), ")"),
      6.28, "right", hard, TRUE)
  }

  # 8. Export the six standalone panels at their original physical sizes in mm.
  panels <- list(
    a = list(width = 183, height = 144, draw = function() { modelKey(); tile_panel("a") }),
    b = list(width = 183, height = 144, draw = function() { modelKey(); tile_panel("b") }),
    c = list(width = 183, height = 96,  draw = function() { modelKey(); domains() }),
    d = list(width = 183, height = 76,  draw = accuracyBands),
    e = list(width = 118.2, height = 78, draw = declines),
    f = list(width = 68.5, height = 74, draw = wrongCounts)
  )

  render <- function(stem, panel, format) {
    target <- paste0(stem, ".", format)
    width <- panel$width
    height <- panel$height
    if (format == "tiff") {
      ragg::agg_tiff(target, width = width, height = height, units = "mm", res = 600,
                     compression = "lzw", background = "white")
    } else if (use_quartz) {
      grDevices::quartz(type = "pdf", file = target, width = width / 25.4,
                        height = height / 25.4, family = font, bg = "white")
    } else {
      grDevices::cairo_pdf(target, width = width / 25.4, height = height / 25.4,
                           family = font, bg = "white")
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    panel$draw()
  }

  for (letter in names(panels)) {
    panel <- panels[[letter]]
    # ym() reads the current page height from this enclosing environment.
    H <- panel$height
    stem <- file.path(outdir, paste0("Figure_5", letter))
    render(stem, panel, "pdf")
    render(stem, panel, "tiff")
    files <- paste0(stem, c(".pdf", ".tiff"))
    stopifnot(all(file.exists(files)), all(file.size(files) > 0))
    message("Wrote ", basename(stem), ".pdf and .tiff")
  }
  # 9. Combined page. The two heatmaps share row labels. Show intervals
  # graphically here and retain the numerical bounds on the standalone pages.
  compact_tiles <- function(top = 16.8) {
    dy <- 3.86
    y <- top + 9.85 + dy * (seq_along(sites) - 0.5)
    textAt(3.6, top + 8.02, "Tumor category", 6.2, "left", navy, TRUE)
    textAt(28.15, top + 8.02, "n", 6.25, "right", navy, TRUE)
    textAt(3.6, y, site_labels$short, 5.92, "left")
    textAt(28.15, y, site$n, 5.96, "right", muted)

    for (letter in c("a", "b")) {
      accuracy <- letter == "a"
      if (accuracy) {
        left <- 3.6
        x0 <- 29.2
        end <- 96.65
        headPanel(left, top, "a", "Accuracy by tumor category (%)", 8.05)
        scaleBar(end - 24, top - 0.12, 24, accPal, c("0", "50", "100"))
        legend <- "95% Wilson CI on a 0\u2013100% scale"
        val <- c(site$acc)
        lo <- c(site$lower)
        hi <- c(site$upper)
        limits <- c(0, 100)
        fill <- accPal[1 + round(val * 5)]
        xc <- 102.635
        textAt(xc, top + 5.55, "Mean (%)", 6.27, "centre", blue, TRUE)
        textAt(xc, top + 8.02, "Correct/total", 5.12, "centre", muted)
        rect(xc, y, 10.93, dy, "#E5EFF9", paper, 0.68)
        textAt(xc, y - dy * 0.232, fmt(tumor$mean_pct), 5.92, "centre", blue, TRUE)
        textAt(xc, y + dy * 0.265, paste0(tumor$correct, "/", tumor$total), 4.94, "centre", navy)
      } else {
        left <- x0 <- 110.7
        end <- 179.4
        headPanel(left, top, "b", "Within-model deviation (pp)", 7.85)
        scaleBar(end - 23.3, top - 0.12, 21.2, devPal, c("\u221240", "0", "+40"))
        legend <- "95% CI on a \u221250 to +50 pp scale"
        val <- c(site$delta)
        lo <- c(site$dlo)
        hi <- c(site$dhi)
        limits <- c(-50, 50)
        fill <- devPal[1 + round((val + 40) * 500/80)]
      }
      intervalMark(left + 5.3, left + 7.55, left + 9.8, top + 3.58, muted, 1.55)
      textAt(left + 11.3, top + 3.58, legend, 6.03, "left", muted)
      dx <- (end - x0)/M
      x <- x0 + (seq_len(M) - 0.5) * dx
      xx <- rep(x, each = length(y))
      yy <- rep(y, M)
      fg <- contrast(fill)
      rect(x, top + 5.79, dx * 0.74, 0.59, modelCols)
      textAt(x, top + 8.02, code, 6.18, "centre", navy, TRUE)
      rect(xx, yy, dx, dy, fill, "white", 0.7)
      if (!accuracy) {
        keep <- (refs[, 2] - 1) * length(y) + refs[, 1]
        rect(xx[keep], yy[keep], dx - 0.37, dy - 0.37, NA, "#263A51", 0.8)
      }
      textAt(xx, yy - 0.52, if (accuracy) fmt(val) else signed(val), 5.55, "centre", fg)
      rail <- ifelse(fg == "white", "#FFFFFF55", "#162F4B3C")
      to_x <- function(value) xx + (dx - 1) * (value - mean(limits))/diff(limits)
      ybar <- yy + 1.03
      seg(xx - (dx - 1)/2, ybar, xx + (dx - 1)/2, ybar, rail, 0.4)
      if (!accuracy) seg(xx, ybar - 0.34, xx, ybar + 0.34, "#627385AA", 0.43)
      intervalMark(to_x(lo), to_x(val), to_x(hi), ybar, fg)
    }

    a <- top + 9.85 + length(y) * dy + 2.69
    b <- a + 3.27
    textAt(3.6, a, "Model \u00d7 tumor category interaction", 6.12, "left", navy, TRUE)
    textAt(3.6, b, testText("interaction"), 6.09, "left")
    seg(42.55, a - 1.43, 42.55, b + 1.16, rule, 0.75)
    textAt(44.2, a, "Deviation", 5.98, "left", navy, TRUE)
    textAt(44.2, b, "(95% CI), pp", 5.98, "left", muted)
    x <- 74.75 + (0:3) * 29.9
    textAt(x, a, paste(code[refs[, 2]], "\u00b7", c("CNS", "Breast", "Urinary system", "Urinary system")),
           6.03, "centre", navy, TRUE)
    textAt(x, b, paste0(signed(site$delta[refs]), " (", fmt(site$dlo[refs]), " to ",
                        fmt(site$dhi[refs]), ")"), 5.87)
  }

  combined <- list(width = 183, height = 255.398, draw = function() {
    modelKey()
    compact_tiles()
    seg(3.6, 88.89, 179.4, 88.89, rule, 0.68)
    domains(top = 92.2, compact = TRUE)
    seg(3.6, 144.16, 179.4, 144.16, rule, 0.68)
    accuracyBands(top = 147.6, compact = TRUE)
    seg(3.6, 194.47, 179.4, 194.47, rule, 0.68)
    declines(t = 198.3, compact = TRUE)
    wrongCounts(t = 198.3, left = 118.1, compact = TRUE)
    textAt(91.5, H - 3.62, "Figure 5", 9.75, "centre", navy, TRUE)
  })
  H <- combined$height
  stem <- file.path(outdir, "Figure_5")
  render(stem, combined, "pdf")
  render(stem, combined, "tiff")
  files <- paste0(stem, c(".pdf", ".tiff"))
  stopifnot(all(file.exists(files)), all(file.size(files) > 0))
  message("Wrote Figure_5.pdf and .tiff")


  writeLines(c(paste("Font:", font), paste("PDF device:", if (use_quartz) "Quartz" else "Cairo"),
               capture.output(utils::sessionInfo())), file.path(outdir, "sessionInfo.txt"))
  message("Figure 5 complete: ", normalizePath(outdir))
}
