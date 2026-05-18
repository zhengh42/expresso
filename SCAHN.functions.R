# Functions for SCAHN
# Author: Hong Zheng 
# Contact: zhengh42@stanford.edu
# Date: 9/22/2025

library(ggplot2)
library(ggsci)
library(ggrepel)
library(ggforce)

#............................................................................................................#
##### Calculate gene scores #####
#............................................................................................................#

geomMean <- function(x, na.rm = T){
  if (!is.numeric(x) && !is.complex(x) && !is.logical(x)) {
    warning("argument is not numeric or logical: returning NA")
    return(as.numeric(NA))
  }
  if (na.rm)
    x <- x[!is.na(x)]
  if (any(x < 0))
    stop("'x' contains negative value(s)")
  
  ### direct method causes overflow errors, use log method instead
  ### return(prod(x)^(1/length(x)))
  return(exp(sum(log(x[x>0]))/length(x)))
}

getGeneScores <- function(geneMtx, pos, neg, makePos = TRUE, out.missing=TRUE){
  if(out.missing){
    genes=unique(c(pos,neg))
    missing=setdiff(genes,rownames(geneMtx))
    #if(length(missing)>=1){
    cat("Missing these genes:",missing,"\n")
    #}
  }
  pos = pos[pos %in% rownames(geneMtx)]
  neg = neg[neg %in% rownames(geneMtx)]
  
  if(makePos){ #If I need to make everything positive
    if(any(geneMtx < 0, na.rm=T)){
      geneMtx <- geneMtx - min(geneMtx, na.rm=T)
    }
  }
  
  if(length(neg)>=1 && length(pos)>=1){
    scores <- apply(geneMtx[pos, , drop=F], 2, geomMean, na.rm=T) - apply(geneMtx[neg, , drop=F], 2, geomMean, na.rm=T)
  }else if(length(pos)>=1){
    scores <- apply(geneMtx[pos, , drop=F], 2, geomMean, na.rm=T)
  }else if(length(neg)>=1){
    scores <- -1*apply(geneMtx[neg, , drop=F], 2, geomMean, na.rm=T)
  }
  
  if(any(is.nan(scores))){ #this means all upgenes or all downgenes were missing from some samples
    nanIndex = which(is.nan(scores))
    for(i in nanIndex){
      my.score = c(geomMean(geneMtx[pos,i,drop=F],na.rm=T),geomMean(geneMtx[neg,i,drop=F],na.rm=T))
      my.score = my.score[!is.nan(my.score)]
      if(length(my.score) == 1){
        scores[i] = my.score
      }else if(length(my.score) == 2){
        scores[i] = my.score[1] - my.score[2]
      }
    }
  }
  
  return(scores)
}

GetRownamesCombineDuplicate <- function(geneMtx, keys){
  if(length(keys) == length(unique(keys))){
    return(geneMtx)
  }
  dupvals = unique(keys[duplicated(keys)])
  duplicateindex = keys %in% dupvals
  duplicategenes = geneMtx[duplicateindex,,drop= F]
  uniquegenes = geneMtx[!duplicateindex,,drop= F]
  rownames(uniquegenes)= as.character(keys[!duplicateindex])
  
  newvals = do.call(rbind, lapply(dupvals, function(val){
    dupindex = which(keys[rownames(duplicategenes)] == val)
    dupmat = duplicategenes[dupindex, , drop = F]
    # replace NA values with the average of the other values in that column
    if(any(is.na(dupmat))){
      dupmat = apply(dupmat, 2, function(x){
        if(any(is.na(x))){
          avg = mean(x[!is.na(x)])
          x[is.na(x)] = avg
        }
        return(x)
      })
    }
    # average all rows
    return(colMeans(dupmat))
  }))
  
  rownames(newvals) = dupvals
  if(any(is.na(rownames(newvals)))){ #removing the row named "NA"
    NArow = which(is.na(rownames(newvals)))
    newvals = newvals[-NArow, ]
  }
  return(rbind(uniquegenes, newvals))
}

#............................................................................................................#
##### Functions for meta-analysis #####
#............................................................................................................#

# ----------------------------------------------------------------------
# 1. pool.inverseVar

# Pool effect sizes across studies using inverse-variance weighting.
#
# Args:
#   g     — Matrix of effect sizes (genes × studies)
#   se.g  — Matrix of standard errors (genes × studies), same dimensions
#   method — "fixed" or "random" (passed to rmeta::meta.summaries)
#
# Returns:
#   Matrix (genes × 8) with columns:
#     n.studies  — number of non-NA studies
#     summary    — pooled effect size
#     se.summary — SE of pooled effect
#     tau2       — between-study variance (NA for fixed-effect)
#     p.value    — two-sided p-value (Wald test)
#     Q          — Cochran's Q heterogeneity statistic
#     df         — degrees of freedom for Q test
#     pval.het   — p-value for heterogeneity
#
# Note: NA/non-finite values are removed per gene. If effect size and
#       SE have NAs in different positions, they are cleaned independently,
#       which could cause misalignment. Ensure NAs are consistent across
#       g and se.g for each gene.

pool.inverseVar <- function(g, se.g, method) {
  require(rmeta)
  stopifnot(identical(rownames(g), rownames(se.g)))
  
  out <- matrix(
    nrow = nrow(g), ncol = 8,
    dimnames = list(
      rownames(g),
      c("n.studies", "summary", "se.summary", "tau2",
        "p.value", "Q", "df", "pval.het")
    )
  )
  
  cleanNA <- function(x) x[!is.na(x) & is.finite(x)]
  
  for (j in seq_len(nrow(g))) {
    e  <- cleanNA(g[j, ])
    se <- cleanNA(se.g[j, ])
    n  <- length(e)
    
    if (n == 1) {
      # Single study: no pooling, just pass through
      summ     <- e
      se.summ  <- se
      tau2     <- NA
      Q.het    <- NA
      df.het   <- NA
      pval.het <- NA
    } else {
      # Pool across studies
      fit      <- meta.summaries(e, se, method = method)
      summ     <- fit$summary
      se.summ  <- fit$se.summary
      tau2     <- ifelse(method == "fixed", NA, fit$tau2)
      Q.het    <- fit$het[1]
      df.het   <- fit$het[2]
      pval.het <- fit$het[3]
      rm(fit)
    }
    
    # Two-sided Wald test p-value
    pval <- 2 * pnorm(abs(summ / se.summ), lower.tail = FALSE)
    
    out[j, ] <- c(n, summ, se.summ, tau2, pval, Q.het, df.het, pval.het)
    rm(e, se, n, summ, se.summ, tau2, pval, Q.het, df.het, pval.het)
  }
  
  return(out)
}

# ----------------------------------------------------------------------
# 2. score_comparison

# Compute per-study effect sizes (Hedges' g) and Wilcoxon p-values
# for case vs control comparisons.
#
# Args:
#   dat      — data.table with columns: variable (gene), pid (study),
#              condition (group label), value (expression)
#   cases    — character vector of case condition labels
#   controls — character vector of control condition labels
#
# Returns:
#   data.table with columns: variable, pid, pval, ES.g, ES.se,
#   Ncase, Ncontrol, samplesize
#
# Notes:
#   - Uses Wilcoxon rank-sum test for p-values
#   - Uses Hedges' g (bias-corrected Cohen's d) for effect sizes
#   - Genes with zero variance across both groups get neutral values
#     (ES=0, p=1) to avoid errors in downstream meta-analysis

score_comparison <- function(dat, cases, controls) {
  require(effsize)
  
  res <- dat[, {
    case_values    <- value[condition %in% cases]
    control_values <- value[condition %in% controls]
    
    if (length(unique(c(case_values, control_values))) == 1) {
      # Invariant expression: assign neutral estimates to avoid errors
      list(
        pval       = 1,
        ES.g       = 0,
        ES.se      = 1,
        Ncase      = length(case_values),
        Ncontrol   = length(control_values),
        samplesize = length(c(case_values, control_values))
      )
    } else {
      wt <- wilcox.test(case_values, control_values)
      cd <- cohen.d(case_values, control_values, hedges.correction = TRUE)
      list(
        pval       = wt$p.value,
        ES.g       = cd$estimate,
        ES.se      = sqrt(cd$var),
        Ncase      = length(case_values),
        Ncontrol   = length(control_values),
        samplesize = length(c(case_values, control_values))
      )
    }
  }, by = .(variable, pid)]
  
  return(res)
}


# ----------------------------------------------------------------------
# 3. metaStats
# End-to-end meta-analysis for a single gene: compute per-study effect
# sizes, then pool them with random-effects inverse-variance weighting.
#
# Designed for generating forest plot data.
#
# Args:
#   dd      — data.table with columns: variable, pid, condition, value
#   geneid  — character, gene identifier to analyze
#   pids    — character vector of study/patient IDs to include
#   case    — character vector of case condition labels
#   control — character vector of control condition labels
#
# Returns:
#   data.table with per-study rows + one "summary" row, containing:
#     ES.g, ES.se, samplesize, pval, rowname, index, gene, label
#   The "label" column is formatted for forest plot annotation
#   (summary row only).

metaStats <- function(dd, geneid, pids, case, control) {
  
  # Per-study effect sizes
  dfes <- score_comparison(
    dd[variable %in% geneid & pid %in% pids],
    cases = case, controls = control
  )
  dfes <- dfes[order(variable)]
  dfes[, rowname := paste0(pid, " (N1 = ", Ncase, ", N0 = ", Ncontrol, ")")]
  dfes[, index := .N:1]
  dfes <- dfes[, .(ES.g, ES.se, samplesize, pval, rowname, index)]
  
  # Pool across studies (random-effects)
  dfes.summary <- pool.inverseVar(
    t(data.frame(genes = dfes$ES.g)),
    t(data.frame(genes = dfes$ES.se)),
    method = "random"
  )
  dfes.summary <- as.data.table(as.data.frame(dfes.summary))
  dfes.summary[, `:=`(
    ES.g       = summary,
    ES.se      = se.summary,
    samplesize = NA_real_,
    pval       = p.value,
    rowname    = "summary",
    index      = 0L
  )]
  
  # Combine per-study and summary rows
  dfes <- rbind(
    dfes,
    dfes.summary[, .(ES.g, ES.se, samplesize, pval, rowname, index)]
  )
  dfes[, gene := geneid]
  
  # Format label for forest plot (summary row only)
  dfes[, label := ifelse(
    rowname == "summary",
    paste0("ES:", round(ES.g, 2), "\npval:", formatC(pval, format = "e", digits = 1)),
    NA_character_
  )]
  
  return(dfes)
}


# ----------------------------------------------------------------------
# 4. metaCorr

# Meta-analysis of pairwise correlations across batches using
# Fisher's z transformation.
#
# For each pair of variables, computes per-batch correlations, then
# pools them using both fixed-effect and random-effects (DerSimonian-Laird)
# inverse-variance weighting in the Fisher z-space.
#
# Args:
#   df     — data.frame containing all variables and batch column
#   vars   — character vector of variable names to correlate
#   batch  — name of the batch/grouping column
#   method — "spearman" or "pearson"
#
# Returns:
#   List with two elements:
#     $summary   — data.frame with one row per variable pair:
#                  var1, var2, k (n batches), n_total,
#                  r/se/p/CI for fixed and random effects,
#                  Q, tau2, I2
#     $per_batch — data.frame with per-batch correlations:
#                  pair, var1, var2, batch, n, r, se, ci_lo, ci_hi

metaCorr <- function(df, vars = paste0("x", 1:20), batch = "batch",
                     method = c("spearman", "pearson")) {
  method <- match.arg(method)
  stopifnot(all(c(vars, batch) %in% names(df)))
  df <- as.data.frame(df)
  
  B <- df[[batch]]
  batches <- split(seq_len(nrow(df)), B)
  pairs <- t(combn(vars, 2))
  
  res <- vector("list", nrow(pairs))
  per_batch <- vector("list", nrow(pairs))
  
  # Clamp correlations to avoid Inf in atanh
  fisher_cap <- function(r) pmax(pmin(r, 0.999999), -0.999999)
  
  for (pi in seq_len(nrow(pairs))) {
    v1 <- pairs[pi, 1]
    v2 <- pairs[pi, 2]
    
    # ── Per-batch correlations ──────────────────────────────────────
    rb <- lapply(names(batches), function(bn) {
      ix <- batches[[bn]]
      x  <- df[[v1]][ix]
      y  <- df[[v2]][ix]
      ok <- is.finite(x) & is.finite(y)
      x  <- x[ok]
      y  <- y[ok]
      n  <- length(x)
      if (n < 3) return(NULL)
      
      r    <- suppressWarnings(cor(x, y, method = method))
      z    <- atanh(fisher_cap(r))
      se_z <- 1 / sqrt(pmax(n - 3, 1e-9))
      ci_z <- z + c(-1, 1) * 1.96 * se_z
      
      data.frame(
        pair = paste(v1, v2, sep = "~"),
        var1 = v1, var2 = v2,
        batch = bn, n = n, r = r, se = se_z,
        ci_lo = tanh(ci_z[1]), ci_hi = tanh(ci_z[2]),
        stringsAsFactors = FALSE
      )
    })
    rb <- do.call(rbind, rb)
    per_batch[[pi]] <- rb
    
    # ── Handle pairs with no usable batches ─────────────────────────
    if (is.null(rb) || nrow(rb) == 0L) {
      res[[pi]] <- data.frame(
        var1 = v1, var2 = v2,
        k = 0, n_total = 0,
        r_fixed = NA, se_fixed = NA, p_fixed = NA,
        ci_fixed_lo = NA, ci_fixed_hi = NA,
        r_random = NA, se_random = NA, p_random = NA,
        ci_random_lo = NA, ci_random_hi = NA,
        Q = NA, tau2 = NA, I2 = NA
      )
      next
    }
    
    # ── Fisher z-transform and inverse-variance weights ─────────────
    z  <- atanh(fisher_cap(rb$r))
    vi <- 1 / pmax(rb$n - 3, 1e-9)   # variance of z
    w  <- 1 / vi                       # fixed-effect weights
    
    # ── Fixed-effect pooling ────────────────────────────────────────
    z_fe     <- sum(w * z) / sum(w)
    se_fe    <- sqrt(1 / sum(w))
    zstat_fe <- z_fe / se_fe
    p_fe     <- 2 * pnorm(abs(zstat_fe), lower.tail = FALSE)
    ci_fe_z  <- z_fe + c(-1, 1) * 1.96 * se_fe
    r_fe     <- tanh(z_fe)
    ci_fe    <- tanh(ci_fe_z)
    
    # ── Heterogeneity statistics ────────────────────────────────────
    Q    <- sum(w * (z - z_fe)^2)            # Cochran's Q
    k    <- nrow(rb)
    cval <- sum(w) - sum(w^2) / sum(w)       # scaling constant
    tau2 <- max(0, (Q - (k - 1)) / pmax(cval, 1e-12))  # DerSimonian-Laird
    I2   <- if (k > 1) max(0, (Q - (k - 1)) / Q) * 100 else NA_real_
    
    # ── Random-effects pooling ──────────────────────────────────────
    w_re     <- 1 / (vi + tau2)
    z_re     <- sum(w_re * z) / sum(w_re)
    se_re    <- sqrt(1 / sum(w_re))
    zstat_re <- z_re / se_re
    p_re     <- 2 * pnorm(abs(zstat_re), lower.tail = FALSE)
    ci_re_z  <- z_re + c(-1, 1) * 1.96 * se_re
    r_re     <- tanh(z_re)
    ci_re    <- tanh(ci_re_z)
    
    res[[pi]] <- data.frame(
      var1 = v1, var2 = v2,
      k = k, n_total = sum(rb$n),
      r_fixed = r_fe, se_fixed = se_fe, p_fixed = p_fe,
      ci_fixed_lo = ci_fe[1], ci_fixed_hi = ci_fe[2],
      r_random = r_re, se_random = se_re, p_random = p_re,
      ci_random_lo = ci_re[1], ci_random_hi = ci_re[2],
      Q = Q, tau2 = tau2, I2 = I2
    )
  }
  
  # ── Assemble output ─────────────────────────────────────────────────
  list(
    summary = {
      out <- do.call(rbind, res)
      rownames(out) <- NULL
      out[order(out$var1, out$var2), ]
    },
    per_batch = do.call(rbind, per_batch)
  )
}


# ----------------------------------------------------------------------
# plotting functions

metaPlots = function(datadf, boxsize = 1, conf.level = 0.95, mycol = "grey",
                     plottitle = NULL, titleface = "plain", stripxface = "plain",labex = 2, textsize = 8, summaryy = c(0, -0.4, 0, 0.4)){
  nth <- function(x, i) {
    x[(i - 1)%%length(x) + 1]
  }
  ci.value <- -qnorm((1 - conf.level)/2)
  
  datadf$lower <- datadf$ES.g - ci.value * datadf$ES.se
  datadf$upper <- datadf$ES.g + ci.value * datadf$ES.se
  datadf$samplesize = datadf$samplesize / max(datadf$samplesize, na.rm = T)
  
  # summary
  if(!"summary" %in% rownames(datadf)){
    datadfsummary = datadf[nrow(datadf),]}
  else{
    datadfsummary = datadf[rowname == "summary"]}
  
  dfpolygon = data.table(x = c(datadfsummary$lower, datadfsummary$ES.g, datadfsummary$upper, datadfsummary$ES.g),
                         y = summaryy)
  
  datadf[nrow(datadf), c("lower", "upper", "samplesize") := list(NA, NA, NA)]
  
  # dfpolygon = data.table(x = c(datadf[rowname == "summary"]$lower, datadf[rowname == "summary"]$ES.g, datadf[rowname == "summary"]$upper, datadf[rowname == "summary"]$ES.g),
  #                        y = summaryy)
  # 
  # datadf[rowname == "summary"]$lower = NA
  # datadf[rowname == "summary"]$upper = NA
  # datadf[rowname == "summary"]$samplesize = NA
  
  p = ggplot(datadf, aes_string(x = "ES.g", y = "index")) +
    theme_bw() +
    geom_vline(xintercept = 0, linetype = 2, alpha = 1, color = "grey62", size = 0.4) +
    geom_hline(yintercept = c(-0.5, 0.5), linetype = 1, alpha = 1, color = textcolor, size = linesize) +
    geom_errorbarh(alpha = 0.8, height = 0.4, size = 0.4, aes_string(xmax = "upper", xmin = "lower"), color = mycol) +
    geom_tile(aes(width = samplesize / 20 * boxsize), height = 0.5, fill = mycol, color = NA) +
    geom_polygon(data = dfpolygon, aes_string(x = "x", y = "y"), fill = mycol, color = NA) +
    scale_y_continuous(position = "right", breaks = datadf$index, labels = datadf$rowname, limits = c(-0.51, max(datadf$index) + 0.51), expand = c(0,0)) +
    labs(x = "effect size", title = plottitle, y = NULL) +
    facet_wrap(. ~ gene, scales = "free_x", nrow = 1) +
    geom_text(data = data.frame(x = labex, y = 0, label = datadfsummary$label), mapping = aes(x = x, y = y, label = label), color = "grey17", size = 2, parse = F, hjust = 0, lineheight = 0.7) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x =element_line(color = "grey67", size = 0.05, linetype = 2),
      panel.grid.major.y = element_blank(),
      panel.background  = element_rect(color = NA, size = 0, fill = "grey98"),
      panel.border = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      axis.text = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "line")),
      axis.text.y = element_text(size = textsize, color = textcolor),
      plot.title = element_text(size = textsize, face = titleface, margin = margin(0, 0, 0, 0, "line")),
      axis.title = element_text(size = textsize, color = textcolor),
      axis.title.x = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "null")),
      axis.title.y = element_text(size = textsize, color = textcolor),
      strip.background = element_rect(color = NA, fill = "grey89", size = 1),
      strip.text.x = element_text(margin = margin(0.08, 0, 0.08, 0, "line"), face = stripxface),
      strip.text.y = element_text(size = textsize, margin = margin(0, 0, 0, 0, "line"))
    )
  return(p)
}

metaCorrPlots = function(datadf, boxsize = 1, conf.level = 0.95, mycol = "grey",
                     plottitle = NULL, titleface = "plain", facettext, stripxface = "plain",labex = 0, textsize = 8, summaryy = c(0, -0.4, 0, 0.4)){
  
  datadf$samplesize = datadf$samplesize / max(datadf$samplesize, na.rm = T)
  datadf$facetvar = facettext
  
  # summary
  if(!"summary" %in% rownames(datadf)){
    datadfsummary = datadf[nrow(datadf),]}
  else{
    datadfsummary = datadf[rowname == "summary"]}
  
  dfpolygon = data.table(x = c(datadfsummary$lower, datadfsummary$corr, datadfsummary$upper, datadfsummary$corr),
                         y = summaryy)
  
  datadf[nrow(datadf), c("lower", "upper", "samplesize") := list(NA, NA, NA)]
  
  p = ggplot(datadf, aes_string(x = "corr", y = "index")) +
    theme_bw() +
    geom_vline(xintercept = 0, linetype = 2, alpha = 1, color = "grey62", size = 0.4) +
    geom_hline(yintercept = c(-0.5, 0.5), linetype = 1, alpha = 1, color = textcolor, size = linesize) +
    geom_errorbarh(alpha = 0.8, height = 0.4, size = 0.4, aes_string(xmax = "upper", xmin = "lower"), color = mycol) +
    geom_tile(aes(width = samplesize / 20 * boxsize), height = 0.6, fill = mycol, color = NA) +
    geom_polygon(data = dfpolygon, aes_string(x = "x", y = "y"), fill = mycol, color = NA) +
    scale_y_continuous(position = "right", breaks = datadf$index, labels = datadf$rowname, limits = c(-0.51, max(datadf$index) + 0.51), expand = c(0,0)) +
    labs(x = "correlation", title = plottitle, y = NULL) +
    facet_wrap(. ~ facetvar, scales = "free_x", nrow = 1) +
    geom_text(data = data.frame(x = labex, y = 0, label = datadfsummary$label), mapping = aes(x = x, y = y, label = label), color = "grey17", size = 2, parse = F, hjust = 0, lineheight = 0.7) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x =element_line(color = "grey67", size = 0.05, linetype = 2),
      panel.grid.major.y = element_blank(),
      panel.background  = element_rect(color = NA, size = 0, fill = "grey98"),
      panel.border = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      axis.text = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "line")),
      axis.text.y = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "line")),
      plot.title = element_text(size = textsize, face = titleface, margin = margin(0, 0, 0, 0, "line"), hjust = 0.5),
      axis.title = element_text(size = textsize, color = textcolor),
      axis.title.x = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "null")),
      axis.title.y = element_text(size = textsize, color = textcolor),
      strip.background = element_blank(),
      strip.text.x = element_text(size = textsize, margin = margin(0.08, 0, 0.08, 0, "line"), face = stripxface),
      strip.text.y = element_text(size = textsize, margin = margin(0, 0, 0, 0, "line"))
    )
  return(p)
}

metaPlotsNoRowName = function(datadf, boxsize = 1, conf.level = 0.95, mycol = "grey",
                              plottitle = NULL, titleface = "plain", stripxface = "plain",labex = 2, textsize = 8, summaryy = c(0, -0.4, 0, 0.4)){
  nth <- function(x, i) {
    x[(i - 1)%%length(x) + 1]
  }
  ci.value <- -qnorm((1 - conf.level)/2)
  
  datadf$lower <- datadf$ES.g - ci.value * datadf$ES.se
  datadf$upper <- datadf$ES.g + ci.value * datadf$ES.se
  datadf$samplesize = datadf$samplesize / max(datadf$samplesize, na.rm = T)
  
  # summary
  datadfsummary = datadf[nrow(datadf),]
  dfpolygon = data.table(x = c(datadfsummary$lower, datadfsummary$ES.g, datadfsummary$upper, datadfsummary$ES.g),
                         y = summaryy)
  
  datadf[nrow(datadf), c("lower", "upper", "samplesize") := list(NA, NA, NA)]
  
  p = ggplot(datadf, aes_string(x = "ES.g", y = "index")) +
    theme_bw() +
    geom_vline(xintercept = 0, linetype = 2, alpha = 1, color = "grey62", size = 0.4) +
    geom_hline(yintercept = c(-0.5, 0.5), linetype = 1, alpha = 1, color = textcolor, size = linesize) +
    geom_errorbarh(alpha = 0.8, height = 0.4, size = 0.4, aes_string(xmax = "upper", xmin = "lower"), color = mycol) +
    geom_tile(aes(width = samplesize / 20 * boxsize), height = 0.5, fill = mycol, color = NA) +
    geom_polygon(data = dfpolygon, aes_string(x = "x", y = "y"), fill = mycol, color = NA) +
    scale_y_continuous(position = "right", breaks = datadf$index, labels = datadf$rowname, limits = c(-0.51, max(datadf$index) + 0.51), expand = c(0,0)) +
    labs(x = "effect size", title = plottitle, y = NULL) +
    facet_wrap(. ~ gene, scales = "free_x", nrow = 1) +
    geom_text(data = data.frame(x = labex, y = 0, label = datadfsummary$label), mapping = aes(x = x, y = y, label = label), color = "grey17", size = 2, parse = F, hjust = 0, lineheight = 0.7) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x =element_line(color = "grey67", size = 0.05, linetype = 2),
      panel.grid.major.y = element_blank(),
      panel.background  = element_rect(color = NA, size = 0, fill = "grey98"),
      panel.border = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      axis.text = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "line")),
      axis.text.y = element_text(size = textsize, color = textcolor),
      plot.title = element_text(size = textsize, face = titleface, margin = margin(0, 0, 0, 0, "line")),
      axis.title = element_text(size = textsize, color = textcolor),
      axis.title.x = element_text(size = textsize, color = textcolor, margin = margin(0, 0, 0, 0, "null")),
      axis.title.y = element_text(size = textsize, color = textcolor),
      strip.background = element_rect(color = NA, fill = "grey89", size = 1),
      strip.text.x = element_text(margin = margin(0.08, 0, 0.08, 0, "line"), face = stripxface),
      strip.text.y = element_text(size = textsize, margin = margin(0, 0, 0, 0, "line"))
    )
  return(p)
}

