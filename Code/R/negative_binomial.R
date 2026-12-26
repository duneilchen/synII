#!/usr/bin/env Rscript
# RNA count-model helper
# Purpose: Fit gene-wise negative-binomial sensitivity models and capture diagnostics.

fit_negative_binomial <- function(context, genes = NULL, suffix = "") {
  suppressPackageStartupMessages(library(MASS))
  RNA <- load_RNA_cache(context)
  counts <- RNA$counts
  meta <- as.data.table(RNA$metadata)
  keep <- rownames(counts)[RNA$keep]
  if (!is.null(genes))
    keep <- intersect(keep, genes)
  out <- result_path(context, "rnaseq")
  cores <- if (.Platform$OS.type == "windows")
    1L else 2L
  all_results <- list()
  for (e in c("YPD", "MgCl2")) {
    m <- as.data.frame(meta[meta$environment == e, ])
    m$sid <- factor(m$segregant_id)
    m$S <- as.numeric(m$tester_state == "synII-derived")
    m$G <- as.numeric(m$haplotype == "R")
    m$offset <- log(m$library_reads/exp(mean(log(m$library_reads))))
    X <- model.matrix(~sid + S + S:G, m)
    stopifnot(
      qr(X)$rank ==
        14, nrow(X) ==
        24
    )
    fun <- function(g) {
      m$y <- as.numeric(counts[g, m$sample])
      ww <- character()
      z <- tryCatch(
        withCallingHandlers(
          glm.nb(
          y ~ sid + S + S:G + offset(offset),
          data = m, control = glm.control(maxit = 60)
        ),
          warning = function(w) {
          ww <<- c(ww, conditionMessage(w))
          invokeRestart("muffleWarning")
          }
        ),
        error = function(x) x
      )
      if (inherits(z, "error"))
        return(
          data.frame(
          gene = g, environment = e, log2_interaction = NA_real_, SE = NA_real_,
          P = NA_real_, theta = NA_real_, converged = FALSE, warning = paste(
            conditionMessage(z),
            collapse = "; "
          )
        )
        )
      cf <- coef(summary(z))
      term <- "S:G"
      if (!term %in% rownames(cf))
        return(NULL)
      phi <- sum(residuals(z, type = "pearson")^2)/z$df.residual
      sc <- sqrt(max(1, phi))
      tt <- cf[term, "Estimate"]/(cf[term, "Std. Error"] * sc)
      data.frame(
        gene = g, environment = e, log2_interaction = cf[term, "Estimate"]/log(2),
        SE = cf[term, "Std. Error"]/log(2),
        P = cf[term, "Pr(>|z|)"], theta = z$theta, converged = isTRUE(z$converged),
        warning = paste(
          unique(ww),
          collapse = "; "
        ),
        Pearson_dispersion = phi, residual_df = z$df.residual, SE_Pearson_scaled = cf[term,
          "Std. Error"]/log(2) *
          sc, P_Pearson_t = 2 * pt(
          abs(tt),
          z$df.residual, lower.tail = FALSE
        )
      )
    }
    ans <- parallel::mclapply(keep, fun, mc.cores = cores)
    ans <- rbindlist(ans, fill = TRUE)
    ans$CI_low <- ans$log2_interaction - 1.96 * ans$SE
    ans$CI_high <- ans$log2_interaction + 1.96 * ans$SE
    ans$accepted <- ans$converged & is.finite(ans$P) &
      ans$warning == ""
    ans$q_BH_all_fits <- p.adjust(ans$P, "BH")
    ans$q_BH_clean_fits <- NA_real_
    ans$q_BH_clean_fits[ans$accepted] <- p.adjust(ans$P[ans$accepted], "BH")
    ans$q_Pearson_t_BH_clean <- NA_real_
    ans$q_Pearson_t_BH_clean[ans$accepted] <- p.adjust(ans$P_Pearson_t[ans$accepted], "BH")
    all_results[[e]] <- ans
    cat(
      "Completed", e, "fits", nrow(ans),
      "clean", sum(ans$accepted),
      "\n"
    )
  }
  all_results <- rbindlist(all_results)
  all_results$method_status <- "Exploratory unmoderated gene-wise negative-binomial sensitivity; asymptotic Wald intervals"
  fwrite(
    all_results, file.path(out, paste0("tables/RNA_negative_binomial", suffix, "_count_sensitivity.csv"))
  )
  sum <- all_results[, list(
    n_fits = .N, n_converged = sum(converged),
    n_warning_free = sum(accepted),
    FDR_all = sum(q_BH_all_fits < 0.05, na.rm = TRUE),
    FDR_clean = sum(q_BH_clean_fits < 0.05, na.rm = TRUE),
    FDR_Pearson_t_clean = sum(q_Pearson_t_BH_clean < 0.05, na.rm = TRUE),
    min_q = min(q_BH_clean_fits, na.rm = TRUE)
  ),
    by = environment]
  fwrite(sum, file.path(out, paste0("tables/RNA_negative_binomial", suffix, "_summary.csv")))
  print(sum)

}
