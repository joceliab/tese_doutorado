##### ==========================================================
##### 0) Pacotes (carregar/instalar)
##### ==========================================================
use_or_install <- function(pkgs) {
  miss <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(miss)) install.packages(miss, quiet = TRUE)
  invisible(lapply(pkgs, library, character.only = TRUE))
}
use_or_install(c("rsm","ggplot2","dplyr","patchwork","viridis","plotly","broom"))
theme_set(theme_minimal(base_size = 12))

##### ==========================================================
##### 1) Dados (FCCD com ponto central)
##### ==========================================================
dados <- data.frame(
  Concentracao = c(0.08,0.08,0.08,0.08,0.08,0.08,0.08,0.08,
                   0.12,0.12,0.12,0.12,0.12,0.12,0.12,0.12,
                   0.08,0.12,0.10,0.10,0.10,0.10,0.10,0.10,0.10),
  Fluxo        = c(0.2,0.2,0.2,0.2,0.8,0.8,0.8,0.8,
                   0.2,0.2,0.2,0.2,0.8,0.8,0.8,0.8,
                   0.5,0.5,0.2,0.8,0.5,0.5,0.5,0.5,0.5),
  Distancia    = c(15,15,20,20,15,15,20,20,
                   15,15,20,20,15,15,20,20,
                   17.5,17.5,17.5,17.5,15,20,17.5,17.5,17.5),
  Voltagem     = c(15,25,15,25,15,25,15,25,
                   15,25,15,25,15,25,15,25,
                   20,20,20,20,20,20,15,25,20),
  Porosidade   = c(51.048,
                   55.179,
                   54.411,
                   57.947,
                   55.004,
                   19.073,
                   84.529,
                   76.705,
                   77.698,
                   55.388,
                   55.401,
                   56.988,
                   46.540,
                   47.550,
                   46.500,
                   59.342,
                   43.658,
                   43.430,
                   38.202,
                   55.689,
                   42.333,
                   46.747,
                   44.092,
                   38.892,
                   44.003)
)
stopifnot(nrow(dados) == 25, all(complete.cases(dados)))

##### ==========================================================
##### 2) Codificação centrada e escalada 
##### ==========================================================
dados_cod <- rsm::coded.data(
  dados,
  C_cod ~ (Concentracao - 0.10)/0.02,   # níveis 0.08, 0.10, 0.12
  F_cod ~ (Fluxo        - 0.50)/0.30,   # níveis 0.2, 0.5, 0.8
  D_cod ~ (Distancia    - 17.5)/2.5,    # níveis 15, 17.5, 20
  V_cod ~ (Voltagem     - 20)/5         # níveis 15, 20, 25
)

##### ==========================================================
##### 3) Modelo completo (2ª ordem) em termos codificados
##### ==========================================================
mod_full <- rsm(Porosidade ~ SO(C_cod, F_cod, D_cod, V_cod), data = dados_cod)
cat("\n=== SUMMARY (mod_full) ===\n"); print(summary(mod_full))
cat("\n=== ANOVA (mod_full) ===\n");  print(anova(mod_full))

##### ==========================================================
##### 4) Seleção hierárquica automática (p<0,05) preservando hierarquia
##### ==========================================================
tab <- as.data.frame(coef(summary(mod_full))); tab$term <- rownames(tab)
tab_sig <- subset(tab, term != "(Intercept)" & `Pr(>|t|)` < 0.05)

lin_vars  <- character(0)   # p.ex.: "C_cod","F_cod"
int_list  <- list()         # p.ex.: c("C_cod","D_cod")
quad_vars <- character(0)   # p.ex.: "F_cod"

for(nm in tab_sig$term){
  if (grepl(":", nm, fixed = TRUE)) {
    pr <- strsplit(nm, ":", fixed = TRUE)[[1]]
    int_list <- append(int_list, list(pr))
    lin_vars <- unique(c(lin_vars, pr))            # garante principais
  } else if (grepl("\\^2", nm)) {
    var <- sub("^I\\((.*)\\^2\\)$", "\\1", nm)     # caso "I(X^2)"
    var <- sub("\\^2$", "", var)                   # caso "X^2"
    quad_vars <- unique(c(quad_vars, var))
    lin_vars  <- unique(c(lin_vars, var))          # garante linear
  } else {
    lin_vars <- unique(c(lin_vars, nm))
  }
}

FO_part  <- if (length(lin_vars) > 0) paste0("FO(", paste(lin_vars, collapse = ", "), ")") else ""
INT_part <- if (length(int_list) > 0) {
  paste(vapply(int_list, function(p) paste0(p[1], ":", p[2]), character(1L)), collapse = " + ")
} else ""
PQ_part  <- if (length(quad_vars) > 0) paste0("PQ(", paste(quad_vars, collapse = ", "), ")") else ""

parts   <- c(FO_part, INT_part, PQ_part); parts <- parts[nchar(parts) > 0]
rhs_red <- if (length(parts) > 0) paste(parts, collapse = " + ") else "FO(C_cod,F_cod,D_cod,V_cod)"  # fallback
form_red_rsm <- as.formula(paste("Porosidade ~", rhs_red))

mod_red <- rsm(form_red_rsm, data = dados_cod)
cat("\n=== SUMMARY (mod_red, rsm) ===\n"); print(summary(mod_red))
cat("\n=== ANOVA (mod_red, rsm) ===\n");  print(anova(mod_red))

##### ==========================================================
##### 5) Métricas de ajuste e escolha do melhor 
##### ==========================================================
metricas <- function(obj, yobs){
  pr <- as.numeric(predict(obj))
  res <- yobs - pr
  mse  <- mean(res^2)
  rmse <- sqrt(mse)
  mape <- mean(abs(res / ifelse(yobs == 0, NA, yobs)), na.rm = TRUE) * 100
  data.frame(MSE=mse, RMSE=rmse, MAPE=mape,
             R2aj = summary(obj)$adj.r.squared,
             AIC = AIC(obj), BIC = BIC(obj), row.names = NULL)
}

# Observação: ajuste 'dados_cod$Porosidade' para o nome correto da sua coluna-resposta, se necessário.
yobs <- dados_cod$Porosidade

met_full <- metricas(mod_full, yobs)
met_red  <- metricas(mod_red,  yobs)

comp <- rbind(
  cbind(Modelo="Completo_RSM", met_full),
  cbind(Modelo="Reduzido_RSM", met_red)
)
cat("\n=== COMPARAÇÃO DE MÉTRICAS ===\n"); print(comp)

## >>> Forçar a escolha do modelo COMPLETO independentemente das métricas
modelo_escolhido <- "Completo_RSM"
cat("\n>>> Melhor modelo (definição do estudo): ", modelo_escolhido, "\n", sep="")
best_rsm <- mod_full

##### ==========================================================
##### 6) Diagnósticos de resíduos (modelo completo)
##### ==========================================================
pred_best  <- as.numeric(fitted(best_rsm))
resid_best <- as.numeric(residuals(best_rsm))
aux <- data.frame(pred = pred_best, resid = resid_best, obs = yobs)

g_res1 <- ggplot(aux, aes(x = pred, y = resid)) +
  geom_point() + geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title="Resíduos vs Ajustado (Modelo Completo)", x="Ajustado (ŷ)", y="Resíduo")

g_res2 <- ggplot(aux, aes(sample = resid)) +
  stat_qq() + stat_qq_line() +
  labs(title="QQ-Plot dos Resíduos (Modelo Completo)")

g_res3 <- ggplot(aux, aes(x = resid)) +
  geom_histogram(bins = 15, color="black") +
  labs(title="Histograma dos Resíduos (Modelo Completo)", x="Resíduo", y="Frequência")

g_res4 <- ggplot(aux, aes(x = pred, y = obs)) +
  geom_point() + geom_abline(slope=1, intercept=0, linetype="dashed") +
  labs(title="Observado vs Ajustado (Modelo Completo)", x="Ajustado (ŷ)", y="Observado (y)")

print((g_res1 + g_res2) / (g_res3 + g_res4))

##### ==========================================================
##### 7) Predições (escala real) com intervalos de predição (modelo completo)
##### ==========================================================
novos <- data.frame(
  Concentracao = c(0.08, 0.10, 0.12),
  Fluxo        = c(0.5, 0.5, 0.5),
  Distancia    = rep(20, 3),
  Voltagem     = c(15, 20, 25)
)

novos_cod <- transform(
  novos,
  C_cod = (Concentracao - 0.10)/0.02,
  F_cod = (Fluxo        - 0.50)/0.30,
  D_cod = (Distancia    - 17.5)/2.5,
  V_cod = (Voltagem     - 20)/5
)

pi_best <- as.data.frame(predict(best_rsm, newdata = novos_cod, interval = "prediction"))
novos_out <- cbind(novos, pi_best)
cat("\n=== Predições (Modelo Completo) ===\n"); print(novos_out)

##### ==========================================================
##### 8) Mapas de contorno 2D — Modelo Completo
##### ==========================================================
contorno_2D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 120, ny = 120){
  ranges <- list(Concentracao=c(0.08,0.12), Fluxo=c(0.2,0.8), Distancia=c(15,20), Voltagem=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)

  for (nm in c("Concentracao","Fluxo","Distancia","Voltagem")) {
    if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]
  }

  grid$C_cod <- (grid$Concentracao - 0.10)/0.02
  grid$F_cod <- (grid$Fluxo        - 0.50)/0.30
  grid$D_cod <- (grid$Distancia    - 17.5)/2.5
  grid$V_cod <- (grid$Voltagem     - 20)/5

  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))

  p1 <- ggplot(grid, aes_string(x = xname, y = yname)) +
    geom_tile(aes(fill = pred)) +
    geom_contour(aes(z = pred), color = "black", alpha = 0.5) +
    scale_fill_viridis_c() +
    labs(title = titulo, fill = "Diâmetro (µm)")

  p2 <- ggplot(grid, aes_string(x = xname, y = yname, z = "pred")) +
    geom_contour_filled(bins = 20) +
    scale_fill_viridis_d() +
    labs(title = paste0(titulo, " (faixas)"), fill = "Diâmetro (µm)")

  p1 + p2
}

centros_reais <- list(Concentracao = 0.10, Fluxo = 0.50, Distancia = 17.5, Voltagem = 20)
pares <- combn(c("Concentracao","Fluxo","Distancia","Voltagem"), 2, simplify = FALSE)

plots_2D <- lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  contorno_2D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste(x, "×", y))
})
print(wrap_plots(plots_2D, ncol = 3))

##### ==========================================================
##### 9) Superfícies 3D — Modelo Completo
##### ==========================================================
superficie_3D <- function(mod_rsm, xname, yname, fix_vals, titulo = "", nx = 60, ny = 60){
  ranges <- list(Concentracao=c(0.08,0.12), Fluxo=c(0.2,0.8), Distancia=c(15,20), Voltagem=c(15,25))
  seqx <- seq(ranges[[xname]][1], ranges[[xname]][2], length.out = nx)
  seqy <- seq(ranges[[yname]][1], ranges[[yname]][2], length.out = ny)
  grid <- expand.grid(x = seqx, y = seqy); names(grid) <- c(xname, yname)

  for (nm in c("Concentracao","Fluxo","Distancia","Voltagem")) {
    if (!nm %in% c(xname,yname)) grid[[nm]] <- fix_vals[[nm]]
  }

  grid$C_cod <- (grid$Concentracao - 0.10)/0.02
  grid$F_cod <- (grid$Fluxo        - 0.50)/0.30
  grid$D_cod <- (grid$Distancia    - 17.5)/2.5
  grid$V_cod <- (grid$Voltagem     - 20)/5

  grid$pred <- as.numeric(predict(mod_rsm, newdata = grid))
  z <- matrix(grid$pred, nrow = nx, ncol = ny, byrow = TRUE)

  plot_ly(x = seqx, y = seqy, z = z) %>%
    add_surface(contours = list(z = list(show = TRUE, usecolormap = TRUE, project = list(z = TRUE)))) %>%
    layout(title = titulo,
           scene = list(xaxis = list(title = xname),
                        yaxis = list(title = yname),
                        zaxis = list(title = "Diâmetro (µm)")))
}

invisible(lapply(pares, function(par){
  x <- par[1]; y <- par[2]
  fix_vals <- centros_reais[setdiff(names(centros_reais), c(x,y))]
  print(superficie_3D(best_rsm, x, y, fix_vals = fix_vals, titulo = paste("3D:", x, "×", y)))
}))

##### ==========================================================
##### 10) Análise canônica e equações (modelo completo)
##### ==========================================================
cat("\n=== Análise canônica (Modelo Completo) ===\n")
print(summary(best_rsm)$canonical)

eq_print <- function(obj){
  cf <- coef(obj); termos <- names(cf)
  out <- sprintf("ŷ = %.6f", cf[1])
  if(length(cf)>1){
    for(i in 2:length(cf)){
      s <- ifelse(cf[i]>=0, " + ", " - ")
      out <- paste0(out, s, sprintf("%.6f", abs(cf[i])), "·", termos[i])
    }
  }
  out
}

##### ==========================================================
##### 13) Ótimo do modelo FULL (ponto estacionário e ótimo com restrições)
##### ==========================================================
# Ponto estacionário (em escala codificada) e em unidades reais
can_full <- canonical(mod_full)             
xs_full  <- can_full$xs                    
cat("\n--- FULL: ponto estacionário (CODIFICADO) ---\n"); print(xs_full)

decode_full <- function(C_cod, F_cod, D_cod, V_cod){
  c(Concentracao = 0.10 + 0.02*C_cod,
    Fluxo        = 0.50 + 0.30*F_cod,
    Distancia    = 17.5 + 2.5*D_cod,
    Voltagem     = 20.0 + 5.0*V_cod)
}
xs_full_real <- as.list(decode_full(xs_full["C_cod"], xs_full["F_cod"], xs_full["D_cod"], xs_full["V_cod"]))
cat("\n--- FULL: ponto estacionário (REAIS) ---\n"); print(xs_full_real)

# Valor previsto no ponto estacionário
new_xs_cod <- data.frame(C_cod = xs_full["C_cod"], F_cod = xs_full["F_cod"],
                         D_cod = xs_full["D_cod"], V_cod = xs_full["V_cod"])
yhat_xs <- as.numeric(predict(mod_full, newdata = new_xs_cod))
cat(sprintf("\nFULL: ŷ no ponto estacionário = %.4f µm\n", yhat_xs))

get_lambda_from_summary <- function(fit){
  sc <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(sc) || is.null(sc$canonical)) return(numeric(0))
  can <- sc$canonical
  # caminhos possíveis, por ordem de preferência
  if (!is.null(can$values))           return(as.numeric(can$values))
  if (!is.null(can$eigen) && !is.null(can$eigen$values))
    return(as.numeric(can$eigen$values))
  numeric(0)
}

get_lambda_from_canonical <- function(fit, threshold = NULL){
  can <- tryCatch({
    if (is.null(threshold)) canonical(fit) else canonical(fit, threshold = threshold)
  }, error = function(e) NULL)
  if (is.null(can)) return(numeric(0))
  if (!is.null(can$lam))             return(as.numeric(can$lam))
  if (!is.null(can$values))          return(as.numeric(can$values))
  if (!is.null(can$eigen$values))    return(as.numeric(can$eigen$values))
  numeric(0)
}

lam <- get_lambda_from_summary(mod_full)

if (length(lam) == 0) lam <- get_lambda_from_canonical(mod_full)
if (length(lam) == 0) lam <- get_lambda_from_canonical(mod_full, threshold = 1e-12)

cat("\nFULL: autovalores da forma quadrática (lambda):\n")
print(lam)

if (length(lam) == 0) {
  stop("Autovalores indisponíveis para classificação. Verifique a versão do pacote 'rsm' e a mensagem de 'near-stationary ridge'.")
}

tol  <- 1e-8
pos  <- sum(lam >  tol)
neg  <- sum(lam < -tol)
zero <- length(lam) - pos - neg

if (pos == length(lam)) {
  cat("Classificação: MÍNIMO local (todos autovalores positivos).\n")
} else if (neg == length(lam)) {
  cat("Classificação: MÁXIMO local (todos autovalores negativos).\n")
} else if (pos > 0 && neg > 0) {
  cat("Classificação: PONTO DE SELA (autovalores com sinais mistos).\n")
} else if (zero > 0 && (pos > 0 || neg > 0)) {
  cat("Classificação: CRISTA/VALE DEGENERADO (há autovalores ~0 indicando direção plana).\n")
} else {
  cat("Classificação: INDETERMINADA.\n")
}
cat("\nEstrutura de summary(mod_full)$canonical:\n")
str(summary(mod_full)$canonical)


# Ótimos com restrições nos limites reais
lower <- c(Concentracao = 0.08, Fluxo = 0.2, Distancia = 15, Voltagem = 25-10) # <-- CORRIGIR: veja nota abaixo
upper <- c(Concentracao = 0.12, Fluxo = 0.8, Distancia = 20, Voltagem = 25)

pred_full_real <- function(par){
  df <- data.frame(
    Concentracao = par[1],
    Fluxo        = par[2],
    Distancia    = par[3],
    Voltagem     = par[4]
  )
  df$C_cod <- (df$Concentracao - 0.10)/0.02
  df$F_cod <- (df$Fluxo        - 0.50)/0.30
  df$D_cod <- (df$Distancia    - 17.5)/2.5
  df$V_cod <- (df$Voltagem     - 20)/5
  as.numeric(predict(mod_full, newdata = df))
}

xs_full_real_num <- c(
  Concentracao = as.numeric(xs_full_real$Concentracao),
  Fluxo        = as.numeric(xs_full_real$Fluxo),
  Distancia    = as.numeric(xs_full_real$Distancia),
  Voltagem     = as.numeric(xs_full_real$Voltagem)
)

if (any(is.na(xs_full_real_num))) {
  xs_full_real_num <- c(Concentracao = 0.10, Fluxo = 0.50, Distancia = 17.5, Voltagem = 20)
}

start <- pmin(pmax(xs_full_real_num, lower), upper)

opt_max <- optim(
  par    = start,
  fn     = function(p) -pred_full_real(p),
  method = "L-BFGS-B",
  lower  = lower,
  upper  = upper
)
stopifnot(opt_max$convergence == 0)
x_max <- opt_max$par
y_max <- -opt_max$value

opt_min <- optim(
  par    = start,
  fn     = function(p)  pred_full_real(p),
  method = "L-BFGS-B",
  lower  = lower,
  upper  = upper
)
stopifnot(opt_min$convergence == 0)
x_min <- opt_min$par
y_min <-  opt_min$value

cat("\n--- FULL: ÓTIMO COM RESTRIÇÕES NA CAIXA (máximo previsto) ---\n")
print(as.list(x_max))
cat(sprintf("ŷ_max = %.4f µm\n", y_max))

cat("\n--- FULL: ÓTIMO COM RESTRIÇÕES NA CAIXA (mínimo previsto) ---\n")
print(as.list(x_min))
cat(sprintf("ŷ_min = %.4f µm\n", y_min))


