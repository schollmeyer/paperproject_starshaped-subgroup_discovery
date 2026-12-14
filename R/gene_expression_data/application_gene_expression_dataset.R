##########################################
# Import data (code from hemberg-lab): https://github.com/hemberg-lab/scRNA.seq.datasets/blob/master/R/treutlein.R
#########################################
library(ggplot2)
library(celltrackR)
## set working directory accordingly !!!

# load additional functions for computing stylized betweenness:
source("../../used_stylized_betweenness_functions.R")
# load additional functions needed for gene expression data (gene filter and scaling has to be applied):
source("../../additional_functions_for_gene_expression_data.R")

### DATA
d <- read.table("../../datasets/nature13173-s4.txt")
d <- t(d)
genes <- d[,1][5:nrow(d)]
# remove genes and bulk samples
d <- d[,2:(ncol(d) - 2)]
exprs_data <- as.data.frame(matrix(as.numeric(d[5:nrow(d),]), ncol = ncol(d)))
rownames(exprs_data) <- genes
colnames(exprs_data) <- d[1,]

### ANNOTATIONS
ann <- data.frame(cell_type1 = d[4,])
rownames(ann) <- d[1,]



############################################

# manual construction of x and y:
 x <- t(exprs_data)
 x <- gene_filter(x)
 x <- log2(1+x)
 dim(x)

 x <- scaling(x)

 context <- oofos:::get_auto_conceptual_scaling(x)


 dim(context)
 #[1]     80 316836


subcontext <- context[,which(colSums(context)==79)]
dim(subcontext)
#[1]   80 6751

# -> VC dimension is 80
# alternatively:
# vc_model <- oofos::compute_extent_vc_dimension(subcontext)
# vc_result <- gurobi::gurobi(vc_model)
#  ->context has VC dimension 80!!!

 y <- ann$cell_type1
 table(y)/length(y)

 # y
#  AT1      AT2       BP ciliated    Clara
#  0.5125   0.1500   0.1625   0.0375   0.1375

objective <- oofos:::compute_objective(data.frame(y=y),"y","AT1")
whole_objective <- oofos:::compute_objective(data.frame(y=y),"y","AT1")

#gbsb <- get_gbsb(x)
#saveRDS(gbsb,"results_treutlein_gbsb/absb.RDS")
gbsb <- readRDS("../../results_treutlein_gbsb/gbsb.RDS")
dimnames(gbsb)[[1]] <- dimnames(gbsb)[[2]] <- dimnames(gbsb)[[3]] <- rownames(x)

# gbsb:
ssd_gbsb <- oofos::discover_starshaped_subgroups(stylized_betweenness=gbsb,objective=objective, complexity_control = 30,complexity_measure=oofos::compute_width)
ssd_gbsb$objval
#[1] 0.6741714



set.seed(1234567)
test_gbsb <- oofos:::compute_starshaped_distr_test(starshaped_discovery_gbsb, n_rep=10000)
saveRDS(starshaped_discovery_gbsb,"results_treutlein/starshaped_discovery_gbsb")
saveRDS(test_gbsb,"results_treutlein/test_gbsb")
# [1] 0.6741714
n_1 <- sum(ssd_gbsb$star*(y=="AT1"))
N_1 <- sum(ssd_gbsb$star)
p <- n_1/N_1
p0 <- mean(y=="AT1")
q <- n_1 *(p-p0)
q
# [1] 11.22917
incidence <- ssd_gbsb$incidence
relation_is_transitive(relations::as.relation(incidence))
# [1] TRUE
rnames <- cnames <- rep("",80)
for(k in (1:80)){
if(y[k]=="AT1"){rnames[k] <- paste("AT1", k)}
 else{rnames[k] <- paste("_ _",k)}
 if(ssd_gbsb$star[k]==1){cnames[k] =paste("S",k)}
 else{cnames[k] <- paste("_",k)}
        
}
rownames(incidence) <- rnames
colnames(incidence) <- cnames
write.csv2(incidence,"incidence.csv",quote=FALSE)

#maximal elements of starshaped sets w.r.t. R(r,.,.)
idxs <- which(ssd_gbsb$star==1)
idxs[oofos:::compute_maximal_elements(incidence[idxs,idxs])]
# [1] 21 33 40 53

##### extensive analysis for gbsb
n_rep <- 1000
set.seed(1234567)
vc_dimensions <- seq(1,80,length.out=80)
p_values <- rep(0,length(vc_dimensions))
p_values_param <- rep(0,length(vc_dimensions))
objvalues <- array(0,c(80,n_rep))
objval <- rep(0,80)
for(k in (1:80)){
  discovery <- oofos::discover_starshaped_subgroups(gbsb,objective=objective,complexity_control = vc_dimensions[k])
  test <- oofos::compute_starshaped_distr_test(discovery,n_rep=n_rep)
  objvalues[k,] <- test$objvalues
  objval[k] <- discovery$objval
  p_values[k] <- test$p_value
  p_values_param[k] <-  (discovery$objval-mean(test$objvalues))/sd(test$objvalues)
  plot(vc_dimensions,(p_values_param))
}


#### specific analysis with sample splittting approach and c = 3

set.seed(123467)
indexs <- sample((1:80),size=40)
objective <- rep(0,80)
objective[indexs] <- oofos:::compute_objective(data.frame(y=y[indexs]),"y","AT1")






#### specific analysis with sample splittting approach and different c values

vcs <- (1:80)
sigmas_train <- p_values_test <- rep(10^-10,80)
for(k in (1:80)){
ssd_gbsb <- oofos::discover_starshaped_subgroups(stylized_betweenness=gbsb,objective=objective, complexity_control = k,complexity_measure=oofos::compute_width)
temp <- oofos::compute_starshaped_distr_test(ssd_gbsb,indexs=indexs,plot_progress=FALSE,n_rep=1000)

 sigmas_train[k] <- (ssd_gbsb$objval - mean(temp$objvalues))/sd(temp$objvalues)



extent <- ssd_gbsb$star

#n_1: number of persons (within the test dataset) in the subgorup with good credit status 
#N_1: size of subgroup (within the test dataset) 

n_1 <- sum((extent*(whole_objective>0))[-indexs] )
N_1 <- sum(extent[-indexs])

#n_1: number of persons (within the test dataset) ouside the subgorup with good credit status 
#N_1: number of persons outside the subgroup (within the test dataset) 
n_2 <- sum(((1-extent)*(whole_objective>0))[-indexs] )
N_2 <- sum((1-extent)[-indexs])

X <- rbind(c(n_1, N_1-n_1),c(n_2,N_2-n_2))
p_values_test[k] <- fisher.test(X,alternative="greater")$p.value
plot(vcs,p_values_test,ylim=c(10^-10,0.1),log="y",type="l")
 lines(vcs, sigmas_train/50, col="blue")
 }

saveRDS(p_values_test,"p_values.test.RDS")
saveRDS(sigmas_train,"sigmas_train.RDS")


library(ggplot2)

# 1. Beispieldaten erstellen
df <- data.frame(
  h = 1:70,
  sigma_train = sigmas_train[(1:70)],
  sigma_test = qnorm(1-p_values_test[(1:70)])
)

# 2. Skalierungsfaktor berechnen
# (Verhältnis der Maximalwerte von Hauptachse zu Nebenachse)
faktor <- max(df$sigma_train) / max(df$sigma_test)

# 3. Plot erstellen
ggplot(df, aes(x = h)) +
  # Erste Kurve (linke Achse - Originalwerte)
  geom_line(aes(y = sigma_train, color = "training data"), linewidth = 1.2) +
  
  # Zweite Kurve (Werte werden mit dem Faktor herunterskaliert!)
  geom_line(aes(y = sigma_test * faktor, color = "test data"), linewidth = 1.2) +
  
  # Y-Achsen definieren
  scale_y_continuous(
    name = "training data", # Linke Achse
    sec.axis = sec_axis(
      transform = ~ . / faktor, # Rückrechnung für die Beschriftung rechts
      name = "test data" # Rechte Achse
    )
  ) +
  
  # Farben und Design anpassen
  scale_color_manual(values = c("training data" = "firebrick", "test data" = "steelblue")) +
  labs(x = "c", color = "") +
  theme_minimal()

