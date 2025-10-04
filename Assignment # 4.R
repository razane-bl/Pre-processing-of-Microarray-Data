library(GEOquery)             # Download GEO datasets (series matrix, raw CEL files)
library(affy)                 # Pre-processing of Affymetrix microarray data (RMA normalization)
library(arrayQualityMetrics)  # QC reports for microarray data
library(dplyr)                # Data manipulation

dir.create("Raw_Data")
dir.create("Clean_Data")
dir.create("Scripts")
dir.create("Results")


# For GSE6044

gse_data <- getGEO("GSE6044", GSEMatrix = TRUE)


# ExpressionSet
eset <- gse_data[[1]]

# Matrix expression
expression_data <- exprs(eset)

# Features
feature_data <- fData(eset)

# Metadata
phenotype_data <- pData(eset)

sum(is.na(phenotype_data$source_name_ch1))


# Untar CEL files if compressed as .tar
untar("Raw_Data/GSE6044_RAW.tar", exdir = "Raw_Data/CEL_Files")


# Read CEL files into R as an AffyBatch object
raw_data <- ReadAffy(celfile.path = "Raw_Data/CEL_Files")

raw_data

#### Quality Control (QC) Before Pre-processing ####

arrayQualityMetrics(expressionset = raw_data,
                    outdir = "Results/QC_Raw_Data",
                    force = TRUE,
                    do.logtransform = TRUE)
# QC after data normalization 

normalized_data <- rma(raw_data)

arrayQualityMetrics(expressionset = normalized_data,
                    outdir = "Results/QC_Normalized_Data",
                    force = TRUE)


#Features number

dim(feature_data) 
# Dimensions: number of probes × number of samples

processed_data <- as.data.frame(exprs(normalized_data))
dim(processed_data)   

#Filtration

row_median <- rowMedians(as.matrix(processed_data))

hist(row_median,
     breaks = 100,
     freq = FALSE,
     main = "Median Intensity Distribution")

threshold <- 3.5 
abline(v = threshold, col = "black", lwd = 2) 

indx <- row_median > threshold 
filtered_data <- processed_data[indx, ]
dim(filtered_data)

#Relabeling 
colnames(filtered_data) <- rownames(phenotype_data)
processed_data <- filtered_data 
class(phenotype_data$source_name_ch1)
phenotype_data$source_name_ch1

groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("Lung samples", "Primary lung cancer samples"),
                 labels = c("normal", "cancer"))

class(groups)
levels(groups)
num_normal <- sum(groups == "normal")
num_normal
num_cancer <- sum(groups == "cancer")
num_cancer

