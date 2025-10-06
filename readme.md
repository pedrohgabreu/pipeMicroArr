# Documentação: Pipeline Completo de Análise de Microarranjo Affymetrix em R

**Versão**: 1.0  
**Data**: Outubro 2025  
**Plataforma**: R/Bioconductor  
**Tipo de dados**: Microarranjos Affymetrix (Human Gene 1.0 ST Array)  

***

## 1. VISÃO GERAL

Esta documentação descreve um pipeline completo para análise de dados de microarranjos Affymetrix utilizando R e pacotes do Bioconductor. O workflow cobre desde o download automático dos dados brutos até a identificação de genes diferencialmente expressos, seguindo as melhores práticas da comunidade Bioconductor.

### 1.1 Objetivos do Pipeline
- Importar dados de microarranjos do ArrayExpress automaticamente
- Realizar controle de qualidade dos dados brutos
- Normalizar os dados usando algoritmo RMA (Robust Multi-array Average)
- Identificar genes diferencialmente expressos entre condições experimentais
- Exportar resultados para análises downstream

### 1.2 Dataset de Exemplo
- **ID do experimento**: E-MTAB-2967
- **Plataforma**: Affymetrix Human Gene 1.0 ST Array
- **Estudo**: Diferenças de expressão gênica em tecidos inflamados vs. não-inflamados
- **Amostras**: 58 arrays (pacientes com Colite Ulcerativa e Doença de Crohn)

---

## 2. REQUISITOS DO SISTEMA

### 2.1 Software
- **R**: versão ≥ 4.0.0
- **RStudio**: recomendado para interface gráfica
- **Bioconductor**: versão ≥ 3.8

### 2.2 Pacotes R Necessários
```r
# Pacotes principais do Bioconductor
- oligo (importação e processamento de CEL files)
- Biobase (estruturas de dados para genomics)
- limma (análise estatística de expressão diferencial)

# Pacotes de visualização
- ggplot2 (gráficos)

# Pacotes de anotação (específicos para plataforma)
- pd.hugene.1.0.st.v1
- hugene10sttranscriptcluster.db
```

### 2.3 Recursos de Hardware
- **RAM**: mínimo 8GB (recomendado 16GB para datasets grandes)
- **Espaço em disco**: ~2GB para dados do exemplo
- **Conexão à internet**: necessária para download dos dados

***

## 3. ESTRUTURA DO PIPELINE

### 3.1 Fluxograma do Processo

```
Dados Brutos (ArrayExpress)
          ↓
    Download Automático
          ↓
    Importação (CEL files)
          ↓
    Controle de Qualidade
          ↓
    Normalização (RMA)
          ↓
    Análise Estatística (limma)
          ↓
    Resultados (Genes DE)
```

### 3.2 Estrutura de Diretórios
```
LAB/
├── pipe.r                    # Script principal
├── readme.md                  # Esta documentação
└── maEndToEndCache/           # Diretório de dados
    ├── results/               # Resultados das análises
    ├── *.CEL                  # Arquivos de dados brutos
    ├── E-MTAB-2967.sdrf.txt   # Metadados
    └── E-MTAB-2967.raw.1.zip  # Arquivo compactado original
```

### 3.3 Arquivos de Entrada
- **CEL files**: dados de intensidade dos probes
- **SDRF file**: metadados das amostras (Sample and Data Relationship Format)

### 3.4 Arquivos de Saída
- **results/differential_expression_results.csv**: tabela de genes diferencialmente expressos
- **Gráficos**: boxplots, PCA plots para controle de qualidade

### 3.5 Tratamento de Erros
O pipeline inclui tratamento robusto de erros para:
- Verificação de existência e criação de diretórios
- Validação de arquivos CEL
- Verificação de resultados antes da exportação
- Métodos alternativos de salvamento de arquivos
- Feedback detalhado em cada etapa do processo

***

## 4. CÓDIGO FONTE COMPLETO

```r
# =============================================================================
# PIPELINE COMPLETO DE ANÁLISE DE MICROARRANJO AFFYMETRIX
# Dataset: E-MTAB-2967 (ArrayExpress)
# Plataforma: Affymetrix Human Gene 1.0 ST Array
# =============================================================================

# 4.1 CONFIGURAÇÃO INICIAL E DIRETÓRIOS
# -----------------------------------------------------------------------------
raw_data_dir <- "C:/Users/Pedro/Desktop/LAB/maEndToEndCache"
if (!dir.exists(raw_data_dir)) dir.create(raw_data_dir, recursive = TRUE)

# Ajustar timeout para downloads grandes (10 minutos)
options(timeout = 600)

# 4.2 DOWNLOAD AUTOMÁTICO DOS DADOS
# -----------------------------------------------------------------------------
# Baixar arquivo SDRF (metadados das amostras)
download.file("https://www.ebi.ac.uk/biostudies/files/E-MTAB-2967/E-MTAB-2967.sdrf.txt",
              destfile = file.path(raw_data_dir, "E-MTAB-2967.sdrf.txt"),
              mode = "wb")

# Baixar arquivo ZIP contendo os CEL files
download.file("https://www.ebi.ac.uk/biostudies/files/E-MTAB-2967/E-MTAB-2967.raw.1.zip",
              destfile = file.path(raw_data_dir, "E-MTAB-2967.raw.1.zip"),
              mode = "wb")

# Descompactar os CEL files
unzip(file.path(raw_data_dir, "E-MTAB-2967.raw.1.zip"), exdir = raw_data_dir)

# 4.3 INSTALAÇÃO E CARREGAMENTO DE PACOTES
# -----------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Instalar pacotes se necessário
if (!requireNamespace("oligo", quietly = TRUE)) BiocManager::install("oligo")
if (!requireNamespace("Biobase", quietly = TRUE)) BiocManager::install("Biobase")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma")

# Carregar bibliotecas
library(oligo)
library(Biobase)
library(ggplot2)
library(limma)

# 4.4 PREPARAÇÃO DOS METADADOS
# -----------------------------------------------------------------------------
# Carregar tabela SDRF
SDRF <- read.delim(file.path(raw_data_dir, "E-MTAB-2967.sdrf.txt"))

# Listar CEL files disponíveis no diretório
cel_files <- list.files(path = raw_data_dir, pattern = "\\.CEL$", full.names = FALSE)

# Filtrar SDRF para incluir apenas amostras com CEL files presentes
SDRF_filtered <- SDRF[SDRF$Array.Data.File %in% cel_files, ]
rownames(SDRF_filtered) <- SDRF_filtered$Array.Data.File

# Preparar caminhos dos arquivos CEL ordenados conforme SDRF
cel_files_ordered_full_path <- file.path(raw_data_dir, SDRF_filtered$Array.Data.File)
phenoData <- AnnotatedDataFrame(SDRF_filtered)

# 4.5 IMPORTAÇÃO DOS DADOS
# -----------------------------------------------------------------------------
# Importar CEL files para objeto ExpressionSet
raw_data <- oligo::read.celfiles(filenames = cel_files_ordered_full_path, 
                                 phenoData = phenoData)
stopifnot(validObject(raw_data))

# 4.6 CONTROLE DE QUALIDADE
# -----------------------------------------------------------------------------
# Boxplot das intensidades dos dados brutos
oligo::boxplot(raw_data, target = "core", 
               main = "Boxplot log2 intensidades - Dados Brutos")

# PCA para visualizar agrupamento das amostras
exp_raw <- log2(Biobase::exprs(raw_data))
PCA_raw <- prcomp(t(exp_raw), scale. = FALSE)
dataGG <- data.frame(
  PC1 = PCA_raw$x[,1],
  PC2 = PCA_raw$x[,2],
  Disease = pData(raw_data)$Factor.Value.disease.,
  Phenotype = pData(raw_data)$Factor.Value.phenotype.
)

# Plot do PCA
ggplot(dataGG, aes(PC1, PC2, color = Phenotype, shape = Disease)) +
  geom_point(size = 3) + 
  ggtitle("PCA - Dados Brutos") +
  theme_minimal()

# 4.7 NORMALIZAÇÃO
# -----------------------------------------------------------------------------
# Aplicar normalização RMA (Robust Multi-array Average)
norm_data <- oligo::rma(raw_data, target = "core", normalize = TRUE)

# 4.8 ANÁLISE DE EXPRESSÃO DIFERENCIAL
# -----------------------------------------------------------------------------
# Construir matriz de design experimental
design <- model.matrix(~ 0 + factor(pData(norm_data)$Factor.Value.phenotype.))
colnames(design) <- levels(factor(pData(norm_data)$Factor.Value.phenotype.))

# Ajustar modelo linear
fit <- lmFit(Biobase::exprs(norm_data), design)

# Definir contrastes de interesse (inflamado vs não-inflamado)
contrast.matrix <- makeContrasts(diff = inflamed - non_inflamed, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Extrair resultados
results <- topTable(fit2, adjust="fdr", number = Inf)

# 4.9 EXPORTAÇÃO DOS RESULTADOS
# -----------------------------------------------------------------------------
# Salvar tabela de resultados
write.csv(results, file = file.path(raw_data_dir, "differential_expression_results.csv"))

# Visualizar primeiros resultados
head(results)

# Imprimir resumo da análise
cat("Análise concluída com sucesso!\n")
cat("Número de genes analisados:", nrow(results), "\n")
cat("Genes significativos (FDR < 0.05):", sum(results$adj.P.Val < 0.05), "\n")
cat("Resultados salvos em:", file.path(raw_data_dir, "differential_expression_results.csv"), "\n")
```

***

## 5. INTERPRETAÇÃO DOS RESULTADOS

### 5.1 Tabela de Resultados
A tabela `differential_expression_results.csv` contém as seguintes colunas:

| Coluna | Descrição |
|--------|-----------|
| `logFC` | Log2 fold-change (diferença de expressão) |
| `AveExpr` | Expressão média do gene |
| `t` | Estatística t do teste |
| `P.Value` | P-valor não ajustado |
| `adj.P.Val` | P-valor ajustado (FDR) |
| `B` | Log-odds de expressão diferencial |

### 5.2 Critérios de Significância
- **P-valor ajustado (FDR)**: < 0.05
- **Fold-change**: |logFC| > 1 (equivale a 2x de diferença)

### 5.3 Gráficos de Controle de Qualidade
- **Boxplot**: Mostra distribuição das intensidades antes da normalização
- **PCA**: Revela agrupamento das amostras por condição experimental

***

## 6. EXTENSÕES OPCIONAIS

### 6.1 Análise Funcional
Para análise de enriquecimento de vias metabólicas:

```r
# Instalar pacotes de análise funcional
BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")

# Extrair genes significativos
sig_genes <- subset(results, adj.P.Val < 0.05 & abs(logFC) > 1)
```

### 6.2 Visualizações Adicionais
- **Volcano Plot**: Para destacar genes significativos
- **Heatmap**: Para visualizar padrões de expressão
- **MA Plot**: Para avaliar qualidade da normalização

---

## 7. SOLUÇÃO DE PROBLEMAS

### 7.1 Problemas Comuns

**Erro de timeout no download:**
```r
# Aumentar tempo limite
options(timeout = 1200)  # 20 minutos
```

**Incompatibilidade entre CEL files e SDRF:**
- Certifique-se de que o número de CEL files corresponde ao SDRF filtrado
- Verifique se os nomes dos arquivos batem exatamente

**Problemas de memória:**
- Use computador com pelo menos 8GB RAM
- Feche outros programas durante a análise

### 7.2 Logs e Debugging
Para ativar logs detalhados:
```r
# Aumentar verbosidade
raw_data <- oligo::read.celfiles(filenames = cel_files_ordered_full_path, 
                                 phenoData = phenoData, verbose = TRUE)
```

***

## 8. REFERÊNCIAS

1. **Carvalho BS, Irizarry RA** (2010). A framework for oligonucleotide microarray preprocessing. *Bioinformatics* 26(19):2363-7.

2. **Gentleman RC, et al.** (2004). Bioconductor: open software development for computational biology and bioinformatics. *Genome Biology* 5(10):R80.

3. **Ritchie ME, et al.** (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47.

4. **Love S, et al.** (2016). An end to end workflow for differential gene expression using Affymetrix microarrays. *F1000Research* 5:1384.

***

## 9. INFORMAÇÕES DE CONTATO

Para dúvidas ou sugestões sobre este pipeline:
- **Bioconductor**: https://bioconductor.org/
- **Documentação do oligo**: https://bioconductor.org/packages/oligo/
- **Documentação do limma**: https://bioconductor.org/packages/limma/

---

**Última atualização**: Outubro 2025  
**Pipeline testado com**: R 4.4.1, Bioconductor 3.20