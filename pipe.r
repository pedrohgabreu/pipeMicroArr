# =============================================================================
# PIPELINE COMPLETO DE ANÁLISE DE MICROARRANJO - CORRIGIDO E ROBUSTO
# Dataset: E-MTAB-2967 (ArrayExpress) | Plataforma: Affymetrix Human Gene 1.0 ST
# =============================================================================

# 1) CONFIGURAÇÃO INICIAL
# Usar a pasta `maEndToEndCache` dentro do workspace por padrão. Isso evita
# apontar para um diretório externo que pode não existir quando o script é
# executado a partir do repositório.
raw_data_dir <- file.path(getwd(), "maEndToEndCache")
# Backward-compat: manter suporte ao caminho antigo se o diretório não existir
if (!dir.exists(raw_data_dir)) {
  old_path <- "C:/Users/Pedro/Desktop/LAB/maEndToEndCache"
  if (dir.exists(old_path)) {
    raw_data_dir <- old_path
  } else {
    # cria o diretório vazio para evitar erros posteriores — mas o script
    # checará se existem arquivos CEL antes de prosseguir.
    dir.create(raw_data_dir, recursive = TRUE, showWarnings = FALSE)
  }
}
options(timeout = 600)

# 2) INSTALAÇÃO E CARREGAMENTO DE PACOTES
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("oligo", quietly = TRUE))
  BiocManager::install("oligo")
if (!requireNamespace("Biobase", quietly = TRUE))
  BiocManager::install("Biobase")
if (!requireNamespace("limma", quietly = TRUE))
  BiocManager::install("limma")
if (!requireNamespace("ggplot2", quietly = TRUE))
  install.packages("ggplot2")

library(oligo)
library(Biobase)
library(limma)
library(ggplot2)

# 3) DOWNLOAD AUTOMÁTICO (SE NECESSÁRIO)
sdrf_file <- file.path(raw_data_dir, "E-MTAB-2967.sdrf.txt")
zip_file  <- file.path(raw_data_dir, "E-MTAB-2967.raw.1.zip")

if (!file.exists(sdrf_file)) {
  message("Baixando SDRF...")
  download.file(
    "https://www.ebi.ac.uk/biostudies/files/E-MTAB-2967/E-MTAB-2967.sdrf.txt",
    destfile = sdrf_file, mode = "wb"
  )
}

if (!file.exists(zip_file)) {
  message("Baixando CEL ZIP (pode demorar)...")
  download.file(
    "https://www.ebi.ac.uk/biostudies/files/E-MTAB-2967/E-MTAB-2967.raw.1.zip",
    destfile = zip_file, mode = "wb"
  )
  message("Descompactando CELs...")
  unzip(zip_file, exdir = raw_data_dir)
}

# 4) PREPARAÇÃO DOS METADADOS E ARQUIVOS
message("Carregando SDRF e preparando lista de CELs...")
SDRF <- read.delim(sdrf_file, stringsAsFactors = FALSE)

# Procurar arquivos CEL (case-insensitive para .CEL / .cel)
cel_files <- list.files(path = raw_data_dir, pattern = "\\.cel$", full.names = FALSE, ignore.case = TRUE)

# Detectar automaticamente a coluna da SDRF que contém os nomes dos arquivos
possible_cols <- c("Array.Data.File", "Array Data File", "Array.Data.File.", "Array.Data.File..", "Array.Data.File..1", "File.Name", "Raw.File")
file_col <- intersect(colnames(SDRF), possible_cols)
if (length(file_col) == 0) {
  # tentar uma heurística mais frouxa
  cand <- grep("array.*file|data.*file|file", colnames(SDRF), ignore.case = TRUE, value = TRUE)
  if (length(cand) > 0) file_col <- cand[1]
}
if (length(file_col) == 0) {
  stop("Não foi possível detectar a coluna de nomes de arquivo na SDRF. Colunas disponíveis: ", paste(colnames(SDRF), collapse = ", "))
}

# Filtrar SDRF para apenas CELs existentes
SDRF_filtered <- SDRF[SDRF[[file_col]] %in% cel_files, ]
rownames(SDRF_filtered) <- SDRF_filtered[[file_col]]

# Caminhos completos dos CELs na ordem do SDRF filtrado
cel_files_ordered_full_path <- file.path(raw_data_dir, SDRF_filtered[[file_col]])
phenoData <- AnnotatedDataFrame(SDRF_filtered)

message("CELs encontrados (no diretório): ", length(cel_files))
message("Amostras (SDRF filtrado): ", nrow(SDRF_filtered))

# Checagens rápidas para evitar passar vetor vazio para oligo::read.celfiles
if (length(cel_files) == 0) {
  stop("Nenhum arquivo CEL (.CEL) encontrado em: ", normalizePath(raw_data_dir))
}
if (nrow(SDRF_filtered) == 0) {
  stop("Nenhum arquivo listado na SDRF corresponde aos CELs encontrados. Verifique a coluna '", file_col, "' na SDRF e os nomes dos arquivos em ", normalizePath(raw_data_dir))
}

# 5) IMPORTAÇÃO DOS DADOS CEL
message("Importando CELs...")
raw_data <- oligo::read.celfiles(
  filenames = cel_files_ordered_full_path,
  phenoData = phenoData,
  verbose = FALSE
)
stopifnot(validObject(raw_data))
message("Importação concluída!")

# 6) CONTROLE DE QUALIDADE BÁSICO
message("Gerando QC básico...")
oligo::boxplot(raw_data, target = "core", main = "Boxplot log2 intensidades - Dados Brutos")

exp_raw <- log2(Biobase::exprs(raw_data))
PCA_raw <- prcomp(t(exp_raw), scale. = FALSE)

dataGG <- data.frame(
  PC1 = PCA_raw$x[,1],
  PC2 = PCA_raw$x[,2],
  Disease = pData(raw_data)$Factor.Value.disease.,
  Phenotype = pData(raw_data)$Factor.Value.phenotype.
)

print(
  ggplot(dataGG, aes(PC1, PC2, color = Phenotype, shape = Disease)) +
    geom_point(size = 3) +
    ggtitle("PCA - Dados Brutos") +
    theme_minimal()
)

# 7) NORMALIZAÇÃO RMA
message("Normalizando com RMA...")
norm_data <- oligo::rma(raw_data, target = "core", normalize = TRUE)
message("Normalização concluída!")

# 8) ANÁLISE DIFERENCIAL (LIMMA) COM NOMES SEGUROS E CONTRASTE DINÂMICO
message("Análise diferencial com limma...")

phenotype <- pData(norm_data)$Factor.Value.phenotype.
message("Resumo dos grupos (phenotype):")
print(table(phenotype))

# Criar fator e design com nomes seguros
phenotype_factor <- factor(phenotype)
orig_levels <- levels(phenotype_factor)
safe_names <- make.names(orig_levels)   # substitui espaços por pontos, etc.

design <- model.matrix(~ 0 + phenotype_factor)
colnames(design) <- safe_names

message("Mapa nível original → nome seguro:")
print(setNames(safe_names, orig_levels))
message("Colunas do design:")
print(colnames(design))
message("Dimensões do design: ", paste(dim(design), collapse = " x "))

if (length(safe_names) < 2) {
  stop("Erro: Menos de dois grupos biológicos disponíveis no phenotype. Verifique o phenoData.")
}

# Definir contraste automaticamente: primeiro nível menos segundo
contrast_formula <- paste0(safe_names[1], " - ", safe_names[2])
message("Contraste aplicado: ", contrast_formula)

fit <- limma::lmFit(Biobase::exprs(norm_data), design)
contrast.matrix <- limma::makeContrasts(contrasts = contrast_formula, levels = design)
fit2 <- limma::contrasts.fit(fit, contrast.matrix)
fit2 <- limma::eBayes(fit2)

# Verificar e debugar os resultados antes da exportação
message("\nVerificando resultados da análise diferencial...")
results <- limma::topTable(fit2, adjust = "fdr", number = Inf)

message("Dimensões dos resultados: ", paste(dim(results), collapse = " x "))
message("Classes das colunas:")
print(sapply(results, class))

# Verificar se temos resultados válidos
if (nrow(results) == 0) {
  warning("Nenhum resultado encontrado na análise diferencial!")
} else {
  message("Encontrados ", nrow(results), " genes na análise.")
}

# 9) EXPORTAÇÃO DOS RESULTADOS
# Garantir que o diretório existe
if (!dir.exists(raw_data_dir)) {
  message("Criando diretório de saída...")
  dir.create(raw_data_dir, recursive = TRUE)
}

# Criar diretório para resultados
results_dir <- file.path(raw_data_dir, "results")
if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
  message("Criado diretório para resultados: ", results_dir)
}

# Definir caminho do arquivo de saída
out_csv <- file.path(results_dir, "differential_expression_results.csv")
message("\nTentando salvar resultados em: ", out_csv)

# Tentar salvar com tratamento de erro explícito
tryCatch({
  write.csv(results, file = out_csv, row.names = TRUE)
  message("Arquivo CSV criado com sucesso!")
}, error = function(e) {
  warning("Erro ao salvar o arquivo: ", e$message)
  message("Tentando método alternativo de salvamento...")
  # Método alternativo usando write.table
  write.table(results, file = out_csv, sep = ",", row.names = TRUE, col.names = TRUE)
})

if (file.exists(out_csv)) {
  message("CSV salvo com sucesso em: ", normalizePath(out_csv))
  message("Tamanho: ", file.info(out_csv)$size, " bytes")
  message("Permissões do arquivo: ", file.info(out_csv)$mode)
} else {
  warning("Não foi possível encontrar o arquivo após tentativa de salvamento: ", out_csv)
  message("Verificando permissões do diretório...")
  message("Permissões do diretório: ", file.info(raw_data_dir)$mode)
}

message("Resumo final:")
message("Amostras analisadas: ", ncol(norm_data))
message("Genes analisados: ", nrow(results))
message("Genes significativos (FDR < 0.05): ", sum(results$adj.P.Val < 0.05, na.rm = TRUE))

message("Preview dos 10 principais genes:")
print(head(results, 10))

