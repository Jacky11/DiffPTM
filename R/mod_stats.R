mod_stats_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h3("Differential analysis"),
    shiny::fluidRow(
      shiny::column(4,
        shiny::checkboxGroupInput(ns("methods"), "Statistical methods (run side by side)",
                                  c("Single model (limma; paired when PTM and proteome samples share names)" = "limma", "MSstatsPTM (model then correct)" = "msstatsptm", "msqrob2PTM (correct then model)" = "msqrob2ptm"),
                                  selected = "limma"),
        shiny::uiOutput(ns("method_note")),
        shiny::p(class = "step-help", "Running time, for 21,770 sites and 4 contrasts on one thread: limma 12 s, msqrob2PTM 1 min, ",
                 "MSstatsPTM 11 min (it fits a model per site and per protein); MSstatsPTM is best kept for a final, confirmatory run."),
        shiny::checkboxGroupInput(ns("analyses"), "Analyses", c("Protein abundance (proteome)" = "protein_DPA", "PTM abundance, not corrected for protein (DPA)" = "ptm_DPA", "PTM usage, corrected for protein (DPU)" = "ptm_DPU"),
                                  selected = c("protein_DPA", "ptm_DPA", "ptm_DPU")),
        shiny::radioButtons(ns("ctype"), "Contrasts", c("Each condition vs a reference" = "vs_reference", "Each pair of conditions" = "pairwise", "Each condition vs the others" = "vs_all"), inline = TRUE),
        shiny::uiOutput(ns("reference_ui")),
        shiny::radioButtons(ns("blocking"), "Within-sample pairing of site and protein (usage) / subject blocking",
                            c("Per-site pairing, fixed sample effect (default, complete pairs)" = "auto",
                              "None (unpaired model, complete pairs)" = "none", "Advanced: consensus correlation, random sample effect (complete pairs)" = "random",
                              "Advanced: none, with degrees of freedom corrected for each site (unpaired model, complete pairs)" = "none_corrected"), inline = FALSE)
      ),
      shiny::column(4,
        shiny::selectInput(ns("pi0"), "Multiple-testing adjustment", c("Benjamini-Hochberg (default)" = "bh", "Adaptive BH, pi0 by Pounds (cp4p)" = "pounds", "Adaptive BH, pi0: abh (cp4p)" = "abh",
                                                                  "Adaptive BH, pi0: st.spline (cp4p)" = "st.spline", "Adaptive BH, pi0: st.boot (cp4p)" = "st.boot", "Adaptive BH, pi0: langaas (cp4p)" = "langaas",
                                                                  "Adaptive BH, pi0: histo (cp4p)" = "histo", "Adaptive BH, pi0: jiang (cp4p)" = "jiang", "Adaptive BH, pi0: slim (cp4p)" = "slim")),
        shiny::numericInput(ns("fdr"), "FDR threshold", 0.05, 0, 1, 0.01),
        shiny::numericInput(ns("fc"), "Minimal fold change (linear; 1 = no fold-change filter)", 1, 1, step = 0.1),
        shiny::numericInput(ns("beta_range"), "Protein-coefficient sensitivity check: departure from 1 (%)", 20, 1, 100, step = 5),
        shiny::p(class = "step-help", "Usage assumes that a site follows its protein one to one. After the fit, the significant usage sites are refitted with the protein term scaled by 1 - x % and 1 + x %. 20 % is the departure seen in one spike-in experiment, not a general value: set it from control data of your protocol when you have them."),
        shiny::actionButton(ns("run"), "Run", class = "btn-primary", icon = shiny::icon("play")),
        shiny::uiOutput(ns("status"))
      ),
      shiny::column(4, shiny::h4("Contrasts to be tested"),
                    shiny::p(class = "step-help", "With a second factor (e.g. time), conditions are compared within each of its levels."),
                    shiny::tableOutput(ns("contrasts")),
                    shiny::uiOutput(ns("r_plot_ui")))
    )
  )
}

mod_stats_server <- function(id, processed) {
  shiny::moduleServer(id, function(input, output, session) {
    output$method_note <- shiny::renderUI({
      miss <- setdiff(c("msstatsptm", "msqrob2ptm"), available_methods())
      if (length(miss)) shiny::p(class = "step-help", "Not installed on this server: ", paste(miss, collapse = ", "))
    })
    output$reference_ui <- shiny::renderUI({
      x <- processed(); shiny::req(x, input$ctype == "vs_reference")
      cc <- unique(x$annotation$ptm$condition)
      ctl <- grep("^(mock|ctrl|control|ctl|cont|wt|wildtype|untreated|untr|vehicle|veh|dmso|ns|unstim|neg|basal|baseline|ref|t0|0h)$", cc, ignore.case = TRUE, value = TRUE)
      shiny::selectInput(session$ns("reference"), "Reference (control) condition", cc, selected = if (length(ctl)) ctl[1] else cc[1])
    })
    contrasts <- shiny::reactive({ shiny::req(processed())
      tryCatch(make_contrasts(processed(), input$ctype, reference = if (input$ctype == "vs_reference") input$reference else NULL),
               error = function(e) NULL) })
    output$contrasts <- shiny::renderTable(contrasts())
    out <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$run, {               # runs immediately (an eventReactive would wait for the Results page)
      x <- processed(); shiny::req(x)
      sel <- intersect(input$methods, available_methods())
      shiny::withProgress(message = "Fitting models", {
        shiny::req(contrasts())
        res <- tryCatch(run_methods(x, contrasts(), methods = sel, analyses = input$analyses, pi0_method = input$pi0, blocking = input$blocking),
                        error = function(e) { shiny::showNotification(conditionMessage(e), type = "error", duration = NULL); NULL })
      })
      shiny::req(res)
      # the normalisation diagnostic found a shift of the PTM assay: significant usage sites of the single model with the other centering
      cs <- if (isTRUE(x$centring$diagnostic_case %in% 2:3) && "limma" %in% sel && "ptm_DPU" %in% input$analyses)
        tryCatch(suppressWarnings(centring_sensitivity(x, contrasts(), fdr = input$fdr, pi0_method = input$pi0, blocking = input$blocking)), error = function(e) NULL)
      # sensitivity of the significant usage sites to the unit protein coefficient (0.8 and 1.2), always run with the default model
      bc <- if ("limma" %in% sel && "ptm_DPU" %in% input$analyses)
        tryCatch(suppressWarnings(usage_beta_check(x, contrasts(), beta = 1 + c(-1, 1) * (input$beta_range %||% 20) / 100, fdr = input$fdr, pi0_method = input$pi0, blocking = input$blocking)), error = function(e) NULL)
      # spread of the effective site-protein correlation over the sites (plot, note and Excel sheet site_protein_correlation)
      sp <- if ("ptm_DPU" %in% input$analyses && !is.null(x$ptm$protein_intensity))
        tryCatch(suppressWarnings(effective_correlation_spread(x)), error = function(e) NULL)
      out(list(x = x, res = res, contrasts = contrasts(), fdr = input$fdr, min_log2fc = log2(input$fc), methods = sel, blocking = input$blocking,
               pi0 = input$pi0, centring = cs, beta = bc, beta_range = input$beta_range %||% 20, spread = sp))
    })
    output$status <- shiny::renderUI({
      s <- out(); shiny::req(s)
      r <- s$res; r$sig <- !is.na(r$adj_pvalue) & r$adj_pvalue < s$fdr & abs(r$log2FC) >= s$min_log2fc
      tab <- stats::aggregate(sig ~ analysis + method, r, sum)
      lab <- c(protein_DPA = "proteins (abundance)", ptm_DPA = "PTM features, abundance (DPA)", ptm_DPU = "PTM features, usage (DPU)")
      us <- tryCatch(usage_summary(s$x, r, s$contrasts, s$fdr)$counts, error = function(e) NULL)
      note <- NULL
      if (!is.null(us) && nrow(us)) {
        u <- us[us$method == us$method[1], , drop = FALSE]
        if (!all(is.na(u$tested_single_mixture)) && sum(u$tested_single_mixture) > 0)
          note <- c(note, sprintf("Significant usage sites (%s): %d on sites replicated across TMT mixtures (reported first; %d when the adjustment is recomputed over these sites) and %d on sites quantified in a single mixture (%d of %d tests). Single-mixture significant sites have no replication of the mixture: treat them as exploratory and report them separately (Excel sheets usage_counts and usage_site_flags).",
                                  u$method[1], sum(u$significant_replicated_mixtures), sum(u$significant_replicated_readjusted), sum(u$significant_single_mixture),
                                  sum(u$tested_single_mixture), sum(u$sites_tested)))
        if (sum(u$significant_large_protein_change) > 0)
          note <- c(note, sprintf("%d of %d significant usage sites (%s) are on sites whose protein changes more than two-fold: they depend most on the assumption that a site follows its protein one to one (flagged in the Excel sheet usage_site_flags; see usage_beta_check()).",
                                  sum(u$significant_large_protein_change), sum(u$sites_significant), u$method[1]))
        n_min <- min(table(groups_of(s$x, "ptm")))
        if (n_min < 3)
          note <- c(note, sprintf("Two samples in a condition: a usage test can be computed, but the variance of a site then rests on very few values and power is low unless site and protein are strongly correlated. Three or more biological replicates per condition are recommended; treat these results as exploratory. Technical replicates of one sample are not biological replicates: average them before the analysis.")) else
        if (sum(u$significant_few_pairs) > 0)
          note <- c(note, sprintf("%d of %d significant usage sites (%s) rest on fewer than three complete site-protein pairs in a condition (column few_pairs of the Excel sheet usage_site_flags).",
                                  sum(u$significant_few_pairs), sum(u$sites_significant), u$method[1]))
        pa <- tryCatch(suppressWarnings(pairing_advice(s$x)), error = function(e) NULL)   # effective correlation and pairing threshold
        if (!is.null(pa) && !is.na(pa$pairing)) note <- c(note, pa$advice)
        if (!is.null(s$spread)) { e <- s$spread$summary
          note <- c(note, sprintf("Spread over sites: the effective correlation of the %d sites with two complete pairs in every condition has a median of %.2f (quartiles %.2f to %.2f). Its standard deviation over sites is %.2f, against %.2f expected from sampling error alone: an estimated %s of the sites are above the threshold r* = %.2f, where pairing gains power, and %s below zero, where an unpaired model understates the variance. The estimate of one site is too imprecise to choose a model site by site (plot on the right; Excel sheet site_protein_correlation).",
                                  e$sites, e$median, e$q25, e$q75, e$sd_estimates, e$sd_sampling, pct(e$share_above_threshold), e$threshold, pct(e$share_below_zero))) }
        if (sum(u$sites_significant) > 0)
          note <- c(note, sprintf("The FDR applies to sites, not to proteins or pathways: the %d significant sites (%s) are carried by %d proteins, and %d proteins are significant in the protein-level test (Excel sheet usage_per_protein, column protein_adj_pvalue).",
                                  sum(u$sites_significant), u$method[1], sum(u$proteins_with_significant_site), sum(u$proteins_significant)))
      }
      if (!is.null(s$beta) && sum(s$beta$called) > 0)
        note <- c(note, sprintf("Protein coefficient: usage assumes that, without a usage change, a site follows its protein one to one. %d of the %d significant usage sites of the single model remain significant when the protein term is scaled by %s and by %s (Excel sheet beta_sensitivity, column robust_to_beta); the others depend on this assumption. Report this check with the significant sites.",
                                sum(s$beta$robust_to_beta), sum(s$beta$called), 1 - s$beta_range / 100, 1 + s$beta_range / 100))
      if (!is.null(s$centring)) { cs <- s$centring$summary
        note <- c(note, sprintf("Normalisation: the PTM assay was shifted between conditions before centering, and the data cannot say whether this is technical or biological. With %s instead of %s, %d of the %d significant usage sites of the single model remain significant (%d significant sites with the other centering; Excel sheets centring_sensitivity and centring_sites). Report the significant sites common to both centerings as independent of this choice.",
                                cs$other_centring[1], cs$centring[1], sum(cs$significant_both), sum(cs$significant), sum(cs$significant_other))) }
      shiny::div(class = "alert alert-success", style = "padding: 8px 12px; margin-top: 10px;",
        shiny::icon("circle-check"), shiny::strong(" Analysis done. "),
        sprintf("Significant at FDR %s, all contrasts: ", s$fdr),
        shiny::tags$ul(style = "margin-bottom: 4px;", lapply(seq_len(nrow(tab)), function(i)
          shiny::tags$li(sprintf("%s, %s: %d", tab$method[i], lab[[tab$analysis[i]]], tab$sig[i])))),
        if (length(note)) shiny::tags$ul(style = "margin-bottom: 4px; color: #8a5a00;", lapply(note, shiny::tags$li)),
        shiny::strong("See 5. Results."))
    })
    output$r_plot_ui <- shiny::renderUI({
      s <- out(); shiny::req(s, s$spread)
      shiny::tagList(shiny::h4("Effective site-protein correlation"), shiny::plotOutput(session$ns("r_plot"), height = "400px"))
    })
    output$r_plot <- shiny::renderPlot({ s <- out(); shiny::req(s, s$spread); plot_effective_correlation(s$x, s$spread) })
    out
  })
}
