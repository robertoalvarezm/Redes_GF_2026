simular_microbioma <-
function(n_taxa = 40, n_muestras = 80, n_modulos = 4,
                               prop_negativos = 0.25, semilla = 2026) {
  set.seed(semilla)
  phyla <- c("Bacillota", "Bacteroidota", "Pseudomonadota",
             "Actinomycetota", "Verrucomicrobiota")
  modulo <- rep_len(seq_len(n_modulos), n_taxa)
  b  <- runif(n_taxa, 0.8, 1.6) * ifelse(runif(n_taxa) < prop_negativos, -1, 1)
  mu <- rnorm(n_taxa, mean = 3, sd = 1.2)
  Z  <- matrix(rnorm(n_muestras * n_modulos), n_muestras, n_modulos)
  log_lambda <- sapply(seq_len(n_taxa), function(i)
    mu[i] + b[i] * Z[, modulo[i]] + rnorm(n_muestras, sd = 0.5))
  conteos <- matrix(rpois(length(log_lambda), exp(log_lambda)), n_muestras, n_taxa)
  colnames(conteos) <- sprintf("ASV_%02d", seq_len(n_taxa))
  rownames(conteos) <- sprintf("M%02d", seq_len(n_muestras))
  taxa <- data.frame(id = colnames(conteos),
                     phylum = sample(phyla, n_taxa, replace = TRUE,
                                     prob = c(0.40, 0.30, 0.15, 0.10, 0.05)),
                     modulo_real = modulo)
  list(conteos = conteos, taxa = taxa)
}
clr <-
function(conteos) t(apply(log(conteos + 0.5), 1, function(x) x - mean(x)))
red_desde_correlacion <-
function(conteos, umbral_rho = 0.5, alfa = 0.01) {
  R <- cor(clr(conteos), method = "spearman")
  n <- nrow(conteos)
  sup <- which(upper.tri(R), arr.ind = TRUE)
  rho <- R[sup]
  t_stat <- rho * sqrt((n - 2) / pmax(1 - rho^2, 1e-12))
  p <- 2 * pt(-abs(t_stat), df = n - 2)
  data.frame(from = colnames(R)[sup[, 1]], to = colnames(R)[sup[, 2]],
             rho = rho, p = p, q = p.adjust(p, method = "BH")) %>%
    filter(abs(rho) >= umbral_rho, q <= alfa) %>%
    arrange(desc(abs(rho)))
}
df_a_d3 <-
function(nodes, edges, id = "id", from = "from", to = "to",
                    agregar_faltantes = FALSE) {
  nodes <- as.data.frame(nodes); edges <- as.data.frame(edges)
  ids <- as.character(nodes[[id]])
  if (anyNA(ids)) stop("Hay identificadores NA en `nodes`.")
  if (anyDuplicated(ids))
    stop("Identificadores duplicados: ",
         paste(unique(ids[duplicated(ids)]), collapse = ", "))

  # Comparamos como texto: evita el fallo silencioso de "1" vs 1
  ext <- unique(c(as.character(edges[[from]]), as.character(edges[[to]])))
  faltan <- setdiff(ext, ids)
  if (length(faltan)) {
    if (!agregar_faltantes)
      stop("Aristas con nodos inexistentes: ", paste(faltan, collapse = ", "))
    warning("Se agregan ", length(faltan), " nodo(s) sin atributos: ",
            paste(faltan, collapse = ", "), call. = FALSE)
    nuevos <- setNames(data.frame(faltan), id)
    nodes <- bind_rows(mutate(nodes, across(all_of(id), as.character)), nuevos)
    ids <- as.character(nodes[[id]])
  }

  aislados <- setdiff(ids, ext)
  if (length(aislados))
    message("Nodos aislados (no es error): ", paste(aislados, collapse = ", "))

  nodes$name <- ids
  edges$source <- match(as.character(edges[[from]]), ids) - 1L
  edges$target <- match(as.character(edges[[to]]),   ids) - 1L
  list(nodes = nodes, links = edges)
}
escala_d3 <-
function(paleta) {
  JS(sprintf("d3.scaleOrdinal().domain(%s).range(%s);",
             jsonlite::toJSON(names(paleta)),
             jsonlite::toJSON(unname(paleta))))
}
tabla_a_sankey <-
function(df, niveles, valor, grupo = niveles[1]) {
  # Un bloque de enlaces por cada par de niveles consecutivos
  links <- bind_rows(lapply(seq_len(length(niveles) - 1), function(i) {
    df %>%
      group_by(origen  = .data[[niveles[i]]],
               destino = .data[[niveles[i + 1]]],
               grupo   = .data[[grupo]]) %>%
      summarise(value = sum(.data[[valor]]), .groups = "drop")
  }))
  # Nodos: todos los nombres que aparecen, con el grupo al que pertenecen.
  # (Se asume que un mismo nombre no aparece en dos niveles distintos.)
  nodes <- bind_rows(
    distinct(links, name = origen,  grupo),
    distinct(links, name = destino, grupo)
  ) %>% distinct(name, .keep_all = TRUE)

  links <- links %>%
    mutate(source = match(origen,  nodes$name) - 1L,
           target = match(destino, nodes$name) - 1L)
  stopifnot(!anyNA(links$source), !anyNA(links$target))
  list(links = as.data.frame(links), nodes = as.data.frame(nodes))
}
agregar_tooltips <-
function(fn, texto) {
  fn$x$nodes$tooltip <- texto
  htmlwidgets::onRender(fn, '
    function(el, x) {
      d3.select(el).selectAll(".node")
        .append("title")
        .text(function(d) { return d.tooltip; });
    }')
}
