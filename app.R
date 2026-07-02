# =============================================================================
# Conditional Q_PC explorer  (two-population toy)
# -----------------------------------------------------------------------------
# Interactive illustration of the conditional Q_PC tests in the mean /
# reaction-norm framework (qpc_plasticity.pdf, rxnorm-sign-qpc.tex).
#
# Two populations A, B sit at the tested PC eigenvector U = (-1/2, +1/2)
# (eigenvalue lambda = 1). Because U _|_ 1, the projection of any trait vector
# is X(Z) = (Z_B - Z_A)/2 -- the between-population contrast, whose slope is what
# each line in the trait-vs-PC plots shows.
#
# Trait state (env-specific, both populations adjustable, each in [-5, 5]):
#   Z1 = (Z1_A, Z1_B), Z2 = (Z2_A, Z2_B)
#   ZM = (Z1 + Z2)/2   (mean),   ZR = Z1 - Z2   (reaction norm, fixed s=+1)
# The two slider groups (environment vs mean/reaction-norm) are two-way coupled.
#
# Genetic (co)variances:  V_A1, V_A2  (log sliders), r (genetic correlation),
#   C_A12 = r * sqrt(V_A1 V_A2);  transformed (Sigma' = T Sigma T'):
#   V_AM = (V_A1 + 2 C_A12 + V_A2)/4,  V_AR = V_A1 - 2 C_A12 + V_A2,
#   C_AMR = (V_A1 - V_A2)/2.
#
# The ENVIRONMENT framing (Z1/Z2 and V_A1/V_A2/r12) is the canonical state: all
# plots are computed from it, and the mean/reaction-norm sliders are a coupled
# alternative control surface that writes into it.
#
# This toy uses the closed-form Q_PC (known variances) rather than `quaint`,
# whose V_A estimation needs >= 3 disjoint PCs.
# =============================================================================

library(shiny)
library(bslib)
library(ggplot2)

# ---- fixed geometry of the two-population example -------------------------
U      <- c(-0.5, 0.5)          # tested PC eigenvector (pop A, pop B)
popx   <- c(-0.5, 0.5)          # x-coordinate of each population in the plots
lambda <- 1                     # eigenvalue

# ---- colours (match rxnorm-sign-qpc.tex) ----------------------------------
col_env1 <- "#1E5AC8"; col_env2 <- "#C82828"
col_mean <- "#1E9678"; col_rxn  <- "#783CB4"
col_sig  <- "#D48A00"; col_ns   <- "#5A5A5A"

# ---- slider resolutions ---------------------------------------------------
STEP_T <- 0.05                  # trait sliders (Z1/Z2, ZM, ZR)
STEP_V <- 0.01                  # log-variance sliders
snap   <- function(x, step) round(x / step) * step

# ---- core statistics ------------------------------------------------------
proj <- function(Z) sum((Z - mean(Z)) * U) / sqrt(lambda)   # = (Z_B - Z_A)/2

ssqrt <- function(v) if (is.finite(v) && v > 1e-9) sqrt(v) else NA_real_

# Unconditional test of focal trait Zf with (true) additive variance Vf.
uncond <- function(Zf, Vf) {
  muf <- mean(Zf)
  list(pred = rep(muf, 2), vcond = Vf, beta = 0,
       Q = proj(Zf) / ssqrt(Vf))
}

# Conditional test of focal Zf given conditioning trait Zc.
#   pred = mu_f 1 + beta (Zc - mu_c 1),  beta = C / Vc,  V' = Vf - C^2/Vc
#   Q    = (X(Zf) - beta X(Zc)) / sqrt(V')
condpair <- function(Zf, Zc, Vf, Vc, C) {
  beta  <- C / Vc
  vcond <- Vf - C^2 / Vc
  pred  <- mean(Zf) + beta * (Zc - mean(Zc))
  list(pred = pred, vcond = vcond, beta = beta,
       Q = (proj(Zf) - beta * proj(Zc)) / ssqrt(vcond))
}

# ---- coupling maps between the two framings -------------------------------
# (put the vector first in pmin/pmax so names survive the clamp)
clamp5  <- function(x) pmax(pmin(x, 5), -5)
clampr  <- function(x, lo, hi) pmax(pmin(x, hi), lo)

derive_mr <- function(z1a, z1b, z2a, z2b)
  c(ZMA = (z1a + z2a) / 2, ZMB = (z1b + z2b) / 2,
    ZRA =  z1a - z2a,      ZRB =  z1b - z2b)

derive_z <- function(zma, zmb, zra, zrb)
  clamp5(c(Z1A = zma + zra / 2, Z2A = zma - zra / 2,
           Z1B = zmb + zrb / 2, Z2B = zmb - zrb / 2))

# genetic (co)variance transform between the two framings.
# env framing state = (V1, V2, r12);  MR framing = (V_AM, V_AR, r_MR)
env2mr <- function(v1, v2, r12) {
  C   <- r12 * sqrt(v1 * v2)
  VAM <- (v1 + 2 * C + v2) / 4; VAR <- v1 - 2 * C + v2; CAMR <- (v1 - v2) / 2
  c(logVAM = clampr(log10(VAM), -3.3, 1),
    logVAR = clampr(log10(VAR), -2.7, 1.6),
    rMR    = clampr(CAMR / sqrt(VAM * VAR), -0.99, 0.99))
}
# inverse; box-clamps V1,V2 to [0.1,10] and keeps Sigma positive-definite.
mr2env <- function(VAM, VAR, rMR) {
  CAMR <- rMR * sqrt(VAM * VAR)
  v1 <- clampr(VAM + CAMR + VAR / 4, 0.1, 10)
  v2 <- clampr(VAM - CAMR + VAR / 4, 0.1, 10)
  C  <- clampr(VAM - VAR / 4, -0.999 * sqrt(v1 * v2), 0.999 * sqrt(v1 * v2))
  c(logVA1 = log10(v1), logVA2 = log10(v2),
    rEnv   = clampr(C / sqrt(v1 * v2), -0.99, 0.99))
}

# =============================================================================
# UI
# =============================================================================
# A log-spaced variance slider: value lives in log10 units; a JS `prettify`
# (below) relabels the handle/ends to the linear value (0.1 ... 10).
logSlider <- function(id, label, value = 0, min = -1, max = 1)
  sliderInput(id, label, min = min, max = max, value = value, step = STEP_V)

# JS: relabel the log-scale sliders so the bubble/min/max read as linear values.
logPrettifyJS <- tags$script(HTML("
  function _p10(x){var v=Math.pow(10,parseFloat(x));
    if(v>=10) return v.toFixed(1);
    if(v>=0.1) return v.toFixed(2);
    if(v>=0.01) return v.toFixed(3);
    return v.toExponential(1);}
  function _applyLog(){['logVA1','logVA2','logVAM','logVAR'].forEach(function(id){
    var el=$('#'+id); if(!el.length) return; var inst=el.data('ionRangeSlider');
    if(inst){inst.update({prettify:_p10});}});}
  $(document).on('shiny:sessioninitialized',function(){setTimeout(_applyLog,150);});
  $(document).on('shiny:value',function(){setTimeout(_applyLog,30);});
"))

# small helper: a labelled block of controls with a short caption
ctrlBlock <- function(title, caption, ...)
  div(class = "ctrl-block",
      div(class = "ctrl-title", title),
      if (!is.null(caption)) div(class = "ctrl-cap", caption),
      ...)

appCSS <- tags$style(HTML("
  .ctrl-block { margin-bottom: .35rem; }
  .ctrl-title { font-weight: 600; font-size: .92rem; margin: .2rem 0 .1rem; }
  .ctrl-cap   { font-size: .78rem; color: #6c757d; line-height: 1.25;
                margin-bottom: .35rem; }
  .var-readout{ font-size: .78rem; color: #495057; margin-top: -.55rem; }
  .irs--shiny .irs-bar, .irs--shiny .irs-handle>i:first-child { }
  .form-group.shiny-input-container { margin-bottom: .5rem; }
  .accordion-button { font-weight: 600; }
  .lead-note { font-size: .86rem; color: #495057; }
"))

controls <- accordion(
  open = c("Trait values", "Overlays"),
  accordion_panel(
    "Trait values",
    ctrlBlock(
      "Environment parameterization  (Z₁, Z₂)",
      "Trait in each environment, per population.",
      fluidRow(
        column(6, sliderInput("Z1A", "Z₁ pop A", -5, 5, 0, STEP_T),
                  sliderInput("Z1B", "Z₁ pop B", -5, 5, 0, STEP_T)),
        column(6, sliderInput("Z2A", "Z₂ pop A", -5, 5, 0, STEP_T),
                  sliderInput("Z2B", "Z₂ pop B", -5, 5, 2, STEP_T)))),
    hr(),
    ctrlBlock(
      "Mean / reaction-norm  (Z_M, Z_R)",
      HTML("Coupled to the sliders above (Z_M = ½(Z₁+Z₂), \
            Z_R = Z₁−Z₂). Values that would push Z₁/Z₂ \
            past ±5 are clamped."),
      fluidRow(
        column(6, sliderInput("ZMA", "Z_M pop A", -5, 5, 0, STEP_T),
                  sliderInput("ZMB", "Z_M pop B", -5, 5, 1, STEP_T)),
        column(6, sliderInput("ZRA", "Z_R pop A", -10, 10, 0, STEP_T),
                  sliderInput("ZRB", "Z_R pop B", -10, 10, -2, STEP_T))))
  ),
  accordion_panel(
    "Genetic (co)variances",
    ctrlBlock(
      "Environment framing",
      HTML("C_A12 = r₁₂·√(V_A1 V_A2)."),
      fluidRow(
        column(6, logSlider("logVA1", "V_A1", 0),
                  div(class = "var-readout", uiOutput("VA1val"))),
        column(6, logSlider("logVA2", "V_A2", 0),
                  div(class = "var-readout", uiOutput("VA2val")))),
      sliderInput("rEnv", "genetic correlation r₁₂",
                  -0.99, 0.99, 0, 0.01)),
    hr(),
    ctrlBlock(
      "Mean / reaction-norm framing",
      HTML("V_AM = ¼(V_A1+2C_A12+V_A2), V_AR = V_A1−2C_A12+V_A2, \
            C_AMR = ½(V_A1−V_A2). Inverses leaving the [0.1,10] box \
            are clamped."),
      fluidRow(
        column(6, logSlider("logVAM", "V_AM", -0.30, min = -3.3, max = 1),
                  div(class = "var-readout", uiOutput("VAMval"))),
        column(6, logSlider("logVAR", "V_AR", 0.30, min = -2.7, max = 1.6),
                  div(class = "var-readout", uiOutput("VARval")))),
      sliderInput("rMR", "genetic correlation r_MR",
                  -0.99, 0.99, 0, 0.01))
  ),
  accordion_panel(
    "Overlays",
    ctrlBlock(
      "Environment panel", NULL,
      checkboxGroupInput("ov1", NULL,
        choices = c("Z₁ | Z₂" = "1g2", "Z₂ | Z₁" = "2g1",
                    "Z₁ (uncond.)" = "1u", "Z₂ (uncond.)" = "2u"),
        selected = "1g2")),
    ctrlBlock(
      "Mean / reaction-norm panel", NULL,
      checkboxGroupInput("ov2", NULL,
        choices = c("Z_M | Z_R" = "mgr", "Z_R | Z_M" = "rgm",
                    "Z_M (uncond.)" = "mu", "Z_R (uncond.)" = "ru"),
        selected = "mgr"))
  )
)

ui <- page_sidebar(
  title = "Conditional Q_PC explorer",
  theme = bs_theme(version = 5, bootswatch = "litera",
                   primary = col_env1, "enable-rounded" = TRUE),
  tags$head(appCSS, logPrettifyJS),
  sidebar = sidebar(
    width = 360, class = "p-2",
    div(class = "lead-note",
        "Populations A (left) and B (right) sit on the tested PC. ",
        "The slope of each line is that trait's projection onto the PC; ",
        "an observed line leaving its shaded ±2 SD bow-tie means |Q| > 2."),
    controls
  ),
  layout_columns(
    col_widths = c(6, 6),
    card(full_screen = TRUE,
         card_header("Environment parameterization"),
         plotOutput("panelEnv", height = "330px")),
    card(full_screen = TRUE,
         card_header("Mean / reaction-norm parameterization"),
         plotOutput("panelMR", height = "330px"))
  ),
  card(full_screen = TRUE,
       card_header("Q_PC statistics — unconditional & conditional"),
       plotOutput("panelQ", height = "300px"),
       card_footer(class = "lead-note",
         HTML(paste0(
           "Bars are the eight univariate statistics against the N(0,1) ",
           "reference; the |z| &lt; 1.96 band is shaded. Env-framing statistics ",
           "use the true V_A1, V_A2, C_A12; MR-framing statistics use the ",
           "transformed V_AM, V_AR, C_AMR. The subtitle reports the ",
           "<b>omnibus</b> multivariate test — the trace of the matrix Q_PC ",
           "statistic, X&prime;(&lambda;&Sigma;<sub>A</sub>)<sup>&minus;1</sup>X ",
           "~ &chi;&sup2;<sub>2</sub>, combining both traits at the single PC. ",
           "It is invariant to the (Z&#8321;,Z&#8322;) &harr; (Z_M,Z_R) ",
           "reparameterization and equals Q(Z&#8322;)&sup2; + Q(Z&#8321;|Z&#8322;)&sup2; ",
           "= Q(Z_M)&sup2; + Q(Z_R|Z_M)&sup2;."))))
)

# =============================================================================
# Server
# =============================================================================
server <- function(input, output, session) {

  # ---- robust two-way slider coupling -------------------------------------
  # Each coupling observer pushes the *other* group's sliders. A programmatic
  # push then fires that group's own observer as an "echo"; we suppress it with
  # a per-group counter of expected echoes. Targets are snapped to the slider
  # grid before pushing, so (a) we only bump the counter when a slider will
  # actually move (no counter drift) and (b) stray extra firings recompute an
  # already-consistent state and push nothing, so they self-terminate.
  mute <- new.env()
  mute$envT <- 0L; mute$mrT <- 0L; mute$envV <- 0L; mute$mrV <- 0L

  consume <- function(k) {
    if (mute[[k]] > 0L) { mute[[k]] <- mute[[k]] - 1L; TRUE } else FALSE
  }
  # Push a whole target group in ONE call (its observer fires once, so we count
  # exactly one echo). `step` may be a per-slider vector. `values`/`current`
  # must align with `ids`.
  pushGroup <- function(k, ids, values, current, step) {
    values  <- snap(values, step)
    changed <- which(abs(values - current) > 1e-9)
    if (length(changed)) {
      mute[[k]] <- mute[[k]] + 1L
      for (i in changed)
        updateSliderInput(session, ids[i], value = unname(values[i]))
    }
  }

  # env traits -> MR traits
  observeEvent(list(input$Z1A, input$Z1B, input$Z2A, input$Z2B), {
    if (consume("envT")) return()
    mr <- derive_mr(input$Z1A, input$Z1B, input$Z2A, input$Z2B)
    pushGroup("mrT", c("ZMA", "ZMB", "ZRA", "ZRB"),
              mr[c("ZMA", "ZMB", "ZRA", "ZRB")],
              c(input$ZMA, input$ZMB, input$ZRA, input$ZRB), STEP_T)
  }, ignoreInit = TRUE)

  # MR traits -> env traits (clamped), then reconcile MR to the representable state
  observeEvent(list(input$ZMA, input$ZMB, input$ZRA, input$ZRB), {
    if (consume("mrT")) return()
    z  <- derive_z(input$ZMA, input$ZMB, input$ZRA, input$ZRB)
    pushGroup("envT", c("Z1A", "Z2A", "Z1B", "Z2B"),
              z[c("Z1A", "Z2A", "Z1B", "Z2B")],
              c(input$Z1A, input$Z2A, input$Z1B, input$Z2B), STEP_T)
    zs  <- snap(z, STEP_T)
    mrc <- derive_mr(zs[["Z1A"]], zs[["Z1B"]], zs[["Z2A"]], zs[["Z2B"]])
    pushGroup("mrT", c("ZMA", "ZMB", "ZRA", "ZRB"),
              mrc[c("ZMA", "ZMB", "ZRA", "ZRB")],
              c(input$ZMA, input$ZMB, input$ZRA, input$ZRB), STEP_T)
  }, ignoreInit = TRUE)

  # env (co)variances -> MR framing
  observeEvent(list(input$logVA1, input$logVA2, input$rEnv), {
    if (consume("envV")) return()
    mr <- env2mr(10^input$logVA1, 10^input$logVA2, input$rEnv)
    pushGroup("mrV", c("logVAM", "logVAR", "rMR"),
              mr[c("logVAM", "logVAR", "rMR")],
              c(input$logVAM, input$logVAR, input$rMR), c(STEP_V, STEP_V, 0.01))
  }, ignoreInit = TRUE)

  # MR (co)variances -> env framing (clamped), then reconcile MR
  observeEvent(list(input$logVAM, input$logVAR, input$rMR), {
    if (consume("mrV")) return()
    en <- mr2env(10^input$logVAM, 10^input$logVAR, input$rMR)
    pushGroup("envV", c("logVA1", "logVA2", "rEnv"),
              en[c("logVA1", "logVA2", "rEnv")],
              c(input$logVA1, input$logVA2, input$rEnv), c(STEP_V, STEP_V, 0.01))
    v1 <- 10^snap(en[["logVA1"]], STEP_V); v2 <- 10^snap(en[["logVA2"]], STEP_V)
    mrc <- env2mr(v1, v2, snap(en[["rEnv"]], 0.01))
    pushGroup("mrV", c("logVAM", "logVAR", "rMR"),
              mrc[c("logVAM", "logVAR", "rMR")],
              c(input$logVAM, input$logVAR, input$rMR), c(STEP_V, STEP_V, 0.01))
  }, ignoreInit = TRUE)

  # ---- assemble all quantities from the canonical (env) framing -----------
  model <- reactive({
    Z1 <- c(input$Z1A, input$Z1B); Z2 <- c(input$Z2A, input$Z2B)
    ZM <- (Z1 + Z2) / 2;           ZR <- Z1 - Z2
    v1 <- 10^input$logVA1; v2 <- 10^input$logVA2
    C12 <- input$rEnv * sqrt(v1 * v2)
    VAM <- (v1 + 2 * C12 + v2) / 4
    VAR <-  v1 - 2 * C12 + v2
    CAMR <- (v1 - v2) / 2
    # omnibus multivariate Q_PC across both traits at the single PC. The two
    # trait projections stack into X = (X(Z1), X(Z2)) ~ MVN(0, lambda*Sigma_A)
    # under neutrality; the matrix Q-statistic is (lambda*Sigma_A)^-1 X X', and
    # its trace = X'(lambda*Sigma_A)^-1 X ~ chi^2_2. Invariant to the
    # (Z1,Z2) <-> (ZM,ZR) reparameterization, so we compute it in either framing.
    Xv    <- c(proj(Z1), proj(Z2))
    Sig   <- matrix(c(v1, C12, C12, v2), 2, 2)
    chi2  <- tryCatch(as.numeric(crossprod(Xv, solve(lambda * Sig, Xv))),
                      error = function(e) NA_real_)
    pomni <- if (is.finite(chi2)) pchisq(chi2, df = 2, lower.tail = FALSE)
             else NA_real_
    list(Z1 = Z1, Z2 = Z2, ZM = ZM, ZR = ZR,
         v1 = v1, v2 = v2, C12 = C12, VAM = VAM, VAR = VAR, CAMR = CAMR,
         chi2 = chi2, pomni = pomni)
  })

  # ---- genetic-variance readouts (true, env-derived values) ---------------
  output$VA1val <- renderUI(sprintf("V_A1 = %.2f", 10^input$logVA1))
  output$VA2val <- renderUI(sprintf("V_A2 = %.2f", 10^input$logVA2))
  output$VAMval <- renderUI(sprintf("V_AM = %.3g", model()$VAM))
  output$VARval <- renderUI(sprintf("V_AR = %.3g", model()$VAR))

  # ---- shared ggplot theme ------------------------------------------------
  theme_qpc <- function()
    theme_minimal(base_size = 12) +
    theme(plot.title       = element_text(face = "bold", size = 12),
          plot.subtitle    = element_text(colour = "grey35", size = 9.5),
          legend.position  = "top",
          legend.margin    = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          axis.title       = element_text(size = 10.5))

  # ---- trait-vs-PC panel builder ------------------------------------------
  # traits:   list of list(Z=, colour=, label=)
  # overlays: list of list(res=<uncond/condpair result>, colour=, label=)
  panel_plot <- function(traits, overlays, subtitle) {
    obs <- do.call(rbind, lapply(traits, function(t)
      data.frame(x = popx, y = t$Z, grp = t$label)))

    # Pre-compute every overlay's geometry so the y-window can include the full
    # extent of each ±2 SD envelope (widest at the two populations); that way a
    # bow-tie is never clipped by the axis.
    yvals   <- obs$y
    ribbons <- list(); segs <- list()
    for (o in overlays) {
      v  <- o$res$vcond; pr <- o$res$pred
      sl <- pr[2] - pr[1]; mid <- mean(pr)
      yvals <- c(yvals, pr)
      if (is.finite(v) && v > 1e-9) {
        xx <- seq(-0.5, 0.5, length.out = 41)
        hw <- 4 * sqrt(v)                        # slope half-width for |Q| = 2
        lP <- mid + (sl + hw) * xx; lM <- mid + (sl - hw) * xx
        ribbons[[length(ribbons) + 1]] <- list(
          df = data.frame(x = xx, ymin = pmin(lP, lM), ymax = pmax(lP, lM)),
          colour = o$colour)
        yvals <- c(yvals, lP, lM)
      }
      segs[[length(segs) + 1]] <- list(
        df = data.frame(x = popx[1], xe = popx[2], y = pr[1], ye = pr[2]),
        colour = o$colour)
    }
    yspan <- range(yvals, na.rm = TRUE)
    pad   <- max(0.4, 0.05 * diff(yspan))
    ylim  <- yspan + c(-pad, pad)

    p <- ggplot() +
      geom_vline(xintercept = popx, colour = "grey90", linewidth = 6, alpha = .35)
    for (rb in ribbons)                         # envelopes (behind)
      p <- p + geom_ribbon(
        data = rb$df, aes(x = x, ymin = ymin, ymax = ymax),
        fill = rb$colour, alpha = 0.12, inherit.aes = FALSE)
    for (sg in segs)                            # predicted mean lines
      p <- p + geom_segment(
        data = sg$df, aes(x = x, xend = xe, y = y, yend = ye),
        colour = sg$colour, linetype = "dashed", linewidth = 0.7,
        inherit.aes = FALSE)
    p +
      geom_line(data = obs, aes(x, y, group = grp, colour = grp), linewidth = 1.1) +
      geom_point(data = obs, aes(x, y, colour = grp), size = 2.8) +
      scale_colour_manual(
        values = setNames(sapply(traits, `[[`, "colour"),
                          sapply(traits, `[[`, "label")),
        breaks = sapply(traits, `[[`, "label"),
        labels = parse(text = sapply(traits, `[[`, "expr"))) +
      scale_x_continuous(breaks = popx, labels = c("pop A", "pop B"),
                         limits = c(-0.72, 0.72), expand = expansion()) +
      coord_cartesian(ylim = ylim) +
      labs(subtitle = subtitle, x = "tested PC", y = "trait value",
           colour = NULL) +
      theme_qpc()
  }

  # ---- Panel 1: environment parameterization ------------------------------
  output$panelEnv <- renderPlot({
    m <- model()
    traits <- list(
      list(Z = m$Z1, colour = col_env1, label = "env1", expr = "Z[1]~'(env 1)'"),
      list(Z = m$Z2, colour = col_env2, label = "env2", expr = "Z[2]~'(env 2)'"))
    ov <- list()
    if ("1g2" %in% input$ov1)
      ov <- c(ov, list(list(res = condpair(m$Z1, m$Z2, m$v1, m$v2, m$C12),
                            colour = col_env1)))
    if ("2g1" %in% input$ov1)
      ov <- c(ov, list(list(res = condpair(m$Z2, m$Z1, m$v2, m$v1, m$C12),
                            colour = col_env2)))
    if ("1u" %in% input$ov1)
      ov <- c(ov, list(list(res = uncond(m$Z1, m$v1), colour = col_env1)))
    if ("2u" %in% input$ov1)
      ov <- c(ov, list(list(res = uncond(m$Z2, m$v2), colour = col_env2)))
    panel_plot(traits, ov,
               "dashed = conditional / unconditional mean; shaded = ±2 SD")
  })

  # ---- Panel 2: mean / reaction-norm parameterization ---------------------
  output$panelMR <- renderPlot({
    m <- model()
    traits <- list(
      list(Z = m$ZM, colour = col_mean, label = "mean", expr = "Z[M]~'(mean)'"),
      list(Z = m$ZR, colour = col_rxn,  label = "rxn",  expr = "Z[R]~'(rxn norm)'"))
    ov <- list()
    if ("mgr" %in% input$ov2)
      ov <- c(ov, list(list(res = condpair(m$ZM, m$ZR, m$VAM, m$VAR, m$CAMR),
                            colour = col_mean)))
    if ("rgm" %in% input$ov2)
      ov <- c(ov, list(list(res = condpair(m$ZR, m$ZM, m$VAR, m$VAM, m$CAMR),
                            colour = col_rxn)))
    if ("mu" %in% input$ov2)
      ov <- c(ov, list(list(res = uncond(m$ZM, m$VAM), colour = col_mean)))
    if ("ru" %in% input$ov2)
      ov <- c(ov, list(list(res = uncond(m$ZR, m$VAR), colour = col_rxn)))
    panel_plot(traits, ov,
               "dashed = conditional / unconditional mean; shaded = ±2 SD")
  })

  # ---- Panel 3: all Q_PC statistics + omnibus -----------------------------
  output$panelQ <- renderPlot({
    m <- model()
    # each row: key (y-axis order), plotmath label, and the statistic
    rows <- list(
      list(key = "Z1",    lab = "Q(Z[1])",
           Q = uncond(m$Z1, m$v1)$Q),
      list(key = "Z2",    lab = "Q(Z[2])",
           Q = uncond(m$Z2, m$v2)$Q),
      list(key = "Z1gZ2", lab = "Q(Z[1]*'|'*Z[2])",
           Q = condpair(m$Z1, m$Z2, m$v1, m$v2, m$C12)$Q),
      list(key = "Z2gZ1", lab = "Q(Z[2]*'|'*Z[1])",
           Q = condpair(m$Z2, m$Z1, m$v2, m$v1, m$C12)$Q),
      list(key = "ZM",    lab = "Q(Z[M])",
           Q = uncond(m$ZM, m$VAM)$Q),
      list(key = "ZR",    lab = "Q(Z[R])",
           Q = uncond(m$ZR, m$VAR)$Q),
      list(key = "ZMgZR", lab = "Q(Z[M]*'|'*Z[R])",
           Q = condpair(m$ZM, m$ZR, m$VAM, m$VAR, m$CAMR)$Q),
      list(key = "ZRgZM", lab = "Q(Z[R]*'|'*Z[M])",
           Q = condpair(m$ZR, m$ZM, m$VAR, m$VAM, m$CAMR)$Q))
    df <- data.frame(
      key = sapply(rows, `[[`, "key"),
      Q   = as.numeric(sapply(rows, `[[`, "Q")),
      stringsAsFactors = FALSE)
    df$key <- factor(df$key, levels = rev(df$key))
    labmap  <- setNames(sapply(rows, `[[`, "lab"), sapply(rows, `[[`, "key"))
    df$sig  <- ifelse(!is.na(df$Q) & abs(df$Q) > 1.96, "|Q| > 1.96", "n.s.")
    finiteQ <- df$Q[is.finite(df$Q)]
    xr <- if (length(finiteQ)) max(2.5, ceiling(max(abs(finiteQ)))) else 2.5

    # omnibus subtitle (chi^2_2), coloured by significance
    omni_sig <- is.finite(m$pomni) && m$pomni < 0.05
    pstr <- if (!is.finite(m$pomni)) "n/a"
            else if (m$pomni < 1e-3) "< 0.001" else sprintf("= %.3f", m$pomni)
    sub <- bquote(paste("Omnibus (both traits, 1 PC):   ",
                        chi[2]^2, " = ", .(sprintf("%.2f", m$chi2)),
                        ",   ", italic(p), " ", .(pstr)))

    ggplot(df, aes(Q, key)) +
      annotate("rect", xmin = -1.96, xmax = 1.96, ymin = -Inf, ymax = Inf,
               fill = "grey88", alpha = 0.7) +
      geom_vline(xintercept = 0, colour = "grey55") +
      geom_vline(xintercept = c(-1.96, 1.96), linetype = "dotted",
                 colour = "grey55") +
      geom_segment(aes(x = 0, xend = Q, y = key, yend = key, colour = sig),
                   linewidth = 1, na.rm = TRUE) +
      geom_point(aes(colour = sig), size = 3.4, na.rm = TRUE) +
      scale_colour_manual(values = c("|Q| > 1.96" = col_sig, "n.s." = col_ns),
                          name = NULL, drop = FALSE) +
      scale_x_continuous(limits = c(-xr, xr)) +
      scale_y_discrete(labels = function(b) parse(text = labmap[b])) +
      labs(subtitle = sub, x = "Q  ~  N(0,1) under neutrality", y = NULL) +
      theme_qpc() +
      theme(panel.grid.major.y = element_blank(),
            axis.text.y = element_text(size = 11),
            plot.subtitle = element_text(
              colour = if (omni_sig) col_sig else "grey35",
              face   = if (omni_sig) "bold" else "plain", size = 10))
  })
}

shinyApp(ui, server)
