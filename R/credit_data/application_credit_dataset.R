
# set working directory
# setwd("C:/Git/paperproject_starshaped-subgroup_discovery")
# needed libraries
library(foreign)
#library(rsubgroup)
library(liver)
library(ggplot2)
# load the data set credit ( https://archive.ics.uci.edu/dataset/144/statlog+german+credit+data)
# Thisis already the curated dataset, compare TODO
# The variable sex (column 9) will be later deleted because it is actually not
# the variable sex but instead a combination of sex and marital status
# data(credit.data)
data(credit)
dat <- credit
dim(dat)
# [1] 1000   21
# 100 data points with 21 variables (including sex (column 9) and target credit status (column21)) 

# generate formal context of covariates (sex (column 9) and credit status (column 21) are excluded)
# the function oofos:::get_auto_conceptual_scaling does an automated conceptual scaling:
# categorical variables are nominally scaled, ordinal and numerical variables are interordinally acaled

whole_context <- oofos:::get_auto_conceptual_scaling(dat[,-c(9,21)])
# 12 nominally scaled and 7 interordinally scaled covariates
# therefore vc Dimension <= 12+7*2 = 26  
dim(whole_context)
# [1] 1000 2094
# VC dimension of the whole context:

#vc_model <- oofos:::compute_extent_vc_dimension( t(unique(t(whole_context))))
#vc_result <- gurobi::gurobi(vc_model,params=list(timelimit=2*24*3600))


# For the classical subgroup discoery we make a sample split approach because
# optimizing under H0 is computationally very expensive
set.seed(1234567)
indexs <- sample((1:1000),size =500)
training_context <- whole_context[indexs,]
test_context <- whole_context[-indexs,]

# generate objective vector for optimization. This corresponds
# (up to a multiplicative constant) to the
# Piatetsky-Shapiro quality function for the target value credit-state==good
objective <- oofos:::compute_objective(dat[indexs,],"credit_risk","good risk")
whole_objective <- oofos:::compute_objective(dat,"credit_risk","good risk")

table(objective)

#objective
#-0.00632911392405063  0.00292397660818713 
                 158                  342 

# 342 good states and 158 bad states


############################################################################
# Classical Subgroup Discovery on a subset of size n=500
############################################################################


# generate gurobi model for classical subgroup discovery
model <- oofos:::optimize_on_context_extents(context=training_context,objective=objective,binary_variables="all" )
# For later computations it is more effective to treat the constraint matrix
# not as a simple triplet matrix
model$A <- as.matrix(model$A)
# add additional constraints that may help to speed up the optimization
model <- oofos:::add_attr_antiimplications(model)
#compute a preliminary result with timelimit of 10 minits
 result_1 <- gurobi::gurobi(model,params=list(timelimit=Inf))
result_1$objval
# [1] 0.3704937


# save result
# saveRDS(result_1,"results_credit_data/result_1.RDS")

# result_1 <- readRDS("results_credit_data/result_1.RDS")


result_1$objval
# [1] 0.3704937

result_1$runtime
# [1] 2745.931

result_1$runtime/60
# [1] 45.76552 computation time ca. 46 minutes






# old: result_1$objval
# [1] 0.3223593
#
#
#result_1$runtime
# [1] 601.01

# use semioptimal solution to tighten the search space via optimistic estimates
# (in the style of M. Boley and H. Grosskreutz. Non-redundant subgroup discovery us-
# ing a closure system.)
# model_2 <- oofos:::add_sos_constraints(model,result_1$objval)
# add semioptimal solution as a start vector
# model_2$start <- round(result_1$x,2)
#result_2 <- gurobi::gurobi(model_2,list(PoolSolutions=20,PoolSearchMode=2))


#saveRDS(result_2,"results_credit_data/result_2.RDS")

# result_2 <- readRDS("results_credit_data/result_2.RDS")

#overall runtie in hours
# (result_1$runtime  + result_2$runtime)/3600
# [1] 9.11968

# result_2$objval

# [1] 0.3572364

#Piatetsky-Shapiro quality value
oofos:::quality(model,result_1)$Piatetsky_Shapiro

# [1] 40.04
#OLD: [1] 38.738

# For comparison: subgroup discovery with R package rsubgroup:
task <- CreateSDTask(dat[indexs,-9], as.target("credit_risk", "good risk"), SDTaskConfig(attributes=colnames(dat[,-9]),qf="ps",method="sdmap",k=1,maxlen=100,discretize=TRUE,nbins=3,nodefaults=FALSE))
result_rsubgroup <- DiscoverSubgroupsByTask(task)
(result_rsubgroup[[1]])@quality
# [1] 39.144

# slot description
(result_rsubgroup[[1]])
# [1] "status=... >= 200 DM / salary for at least 1 year" "other_debtors=none"    

# OLD [1] 38.328
# value is a little bit smaller than for exhaustive subgroup discovery via MILP




# Subgroup with largest value of the Piatetsky-Shapiro quality function
extent <- round(result_1$x[(1:500)],2)
intent <- round(result_1$x[-(1:500)],2)
colnames(training_context)[which(intent==1)]
# ...
# manually read out extreme attributes:

# "status: ... >= 200 DM / salary for at least 1 year"
# credit_amount in [518,15653]
# duration in [4,60]  # *
# age in [20,65] # min*




# Sample Splitting analysis of statistical significance

pre_extent <- rep(0,1000)
pre_extent[indexs[which(result_1$x>=0.5)]] <- 1
intent <- oofos:::compute_psi(pre_extent,whole_context)
extent <- oofos:::compute_phi(intent,whole_context)

#n_1: number of persons (within the test dataset) in the subgorup with good credit status 
#N_1: size of subgroup (within the test dataset) 
n_1 <- sum((extent*(whole_objective>0))[-indexs] )
N_1 <- sum(extent[-indexs])

#n_2: number of persons (within the test dataset) ouside the subgorup with good credit status 
#N_2: number of persons outside the subgroup (within the test dataset) 
n_2 <- sum(((1-extent)*(whole_objective>0))[-indexs] )
N_2 <- sum((1-extent)[-indexs])

X <- rbind(c(n_1, N_1-n_1),c(n_2,N_2-n_2))
fisher.test(X,alternative="greater")


     Fisher's Exact Test for Count Data

data:  X
p-value = 5.054e-12
alternative hypothesis: true odds ratio is greater than 1
95 percent confidence interval:
 3.129885      Inf
sample estimates:
odds ratio 
  4.824012 






############################################################################
# Sample splitting test
############################################################################
# TODO
extent <- round(result_2$x[(1:500)],2)
intent <- round(result_2$x[-(1:500)],2)
extent_test <- oofos:::compute_phi(intent,test_context)
test_objective <- oofos:::compute_objective(dat[-indexs,],"class","good")
observed_test_statistic <- sum(test_objective*extent_test)
observed_test_statistic

n_rep <-1000000
h0 <- rep(0, n_rep)
set.seed(1234567)
for(k in (1:n_rep)){
  h0[k] <- sum(sample(test_objective)*extent_test)
}
plot(ecdf(h0))
mean(h0 >= observed_test_statistic)

#0

############################################################################
############################################################################
############################################################################
############################################################################
############################################################################

#  END OF CURATED PART

############################################################################
############################################################################
############################################################################
############################################################################
############################################################################

############################################################################
# Classical Subgroup Discovery on a subset of size n=500
############################################################################
# Laufzeit ca 40 min
#unter H0: Laufzeit ca. > 83864s
# unter H0 mit gleichem Trick: 13040.84 s
# mit bestem SOS constraint: 3274s

result_2$objval
#[1] 0.1326288
set.seed(1234567)
indexs <- sample((1:1000),size=500)
sampled_context <- context[indexs,]

sampled_objective <- oofos:::compute_objective(dat[indexs,],"class","good")

model_sampled <- oofos:::optimize_on_context_extents(context=sampled_context,objective=sampled_objective,binary_variables="all" )
model_2_sampled <- oofos:::add_attr_antiimplications(model_sampled)
model_2_sampled <- oofos:::add_sos_constraints(model_2_sampled,0.278)
result_sampled <- gurobi::gurobi(model_2_sampled,list(timelimit=60*40))


############################################################################
# Starshaped Subgroup Discovery with angle based stylized betweenness
############################################################################

indexs_numerical_variables <- c(2,5,8,11,13,16,18)

absb <- get_absb(as.matrix(dat[,indexs_numerical_variables]))

saveRDS(absb,"results_credit_data/absb.RDS")

## obsb

#obsb <- get_obsb(training_context)
#obsb <- readRDS("results_credit_data_final_n_500/obsb.RDS")
obsb <- readRDS("R/credit_data/obsb_500.RDS")
ssd_vc_5 <- oofos:::discover_starshaped_subgroups(stylized_betweenness=obsb,objective=objective,complexity_measure=oofos:::compute_width,complexity_control=5,params=list(outputflag=1))
saveRDS(ssd_vc_5,"results_credit_data_ssd_vc_5")
test_vc_5 <- oofos::compute_starshaped_distr_test(ssd_vc_5)



#sample splitting
objective2 <- oofos:::compute_objective(dat[indexs,],"class","good",weights=c(rep(1,250),rep(0,250)))
gc();ssd_vc_40_sample_splitting <- oofos:::discover_starshaped_subgroups(stylized_betweenness=obsb,objective=objective2,complexity_measure=oofos:::compute_width,complexity_control=40,params=list(outputflag=0))
gc();ssd_vc_50_sample_splitting <- oofos:::discover_starshaped_subgroups(stylized_betweenness=obsb,objective=objective2,complexity_measure=oofos:::compute_width,complexity_control=50,params=list(outputflag=0))


#TODO
mask <- c(rep(0,250),rep(1,250))
star <- ssd_vc_40_sample_splitting$star


n_1 <- sum(mask * star *(objective>0))
N_1 <- sum(mask * star )

n_2 <- sum(mask * (1-star) *(objective>0))
N_2 <- sum(mask *(1- star) )

X <- rbind(c(n_1, N_1-n_1),c(n_2,N_2-n_2))> system.time(ssd_vc_99 <- oofos::discover_starshaped_subgroups(obsb,objective=whole_objective,complexity_measure=oofos:::compute_width,complexity_control=25))
======================================================================================================================
   
#########

###starshaped subgroup discovery with vc=25

user    system   elapsed 
80081.296  3080.667 83160.384 
fisher.test(X,alternative="greater")


ssd <- readRDS("ssd_vc_25_curated.RDS")
incidence <- ssd$incidence
idxs <- which(ssd$star==1)
incidence2 <- incidence[idxs,idxs]
temp <- oofos:::compute_maximal_elements(incidence2)

size <- rep(0,length(temp))
for(k in seq_len(length(temp))){
  size[k] <- sum(incidence2[,temp[k]])
}

o <- order(size,decreasing=TRUE)


o <- o[(1:15)]
(size[o])
ids <- idxs[temp[o]]


df_table <- dat[c(ssd$center_id,ids), -c(9,21)] 
df_table <- cbind(df_table, data.frame(size=c(0,size[o])))




#sample splitting

train_objective <- rep(0,1000)
train_objective[indexs] <- objective

ssd <- discover_starshaped_subgroups_recompute(ssd,train_objective)

extent <- ssd$x


###### in training dataset


#n_1: number of persons (within the test dataset) in the subgorup with good credit status 
#N_1: size of subgroup (within the test dataset) 
n_1 <- sum((extent*(whole_objective>0))[indexs] )
n_1_0 <- sum((extent*(whole_objective<0))[indexs] )
N_1 <- sum(extent[indexs])
#n_2: number of persons (within the test dataset) ouside the subgorup with good credit status 
#N_2: number of persons outside the subgroup (within the test dataset) 
n_2 <- sum(((1-extent)*(whole_objective>0))[indexs] )
N_2 <- sum((1-extent)[indexs])

q <- sum(extent[indexs])*(n_1/N_1 -(n_1+ n_2)/(N_1+N_2))
# (empirical) Odds Ratio:
OR <- (n_1/(N_1 - n_1)) / (n_2/(N_2-n_2))
p <- n_1/N_1
p0 <- (n_1 +n_2)/(N_1 + N_2)

D_n <- n_1/sum(whole_objective[indexs]>0) -  n_1_0/sum(whole_objective[indexs] <0)


#X <- rbind(c(n_1, N_1-n_1),c(n_2,N_2-n_2))
#fisher.test(X,alternative="greater")

# test dataset
########################
#n_1: number of persons (within the test dataset) in the subgorup with good credit status 
#N_1: size of subgroup (within the test dataset) 
n_1 <- sum((extent*(whole_objective>0))[-indexs] )

n_1_0 <- sum((extent*(whole_objective<0))[-indexs] )
N_1 <- sum(extent[-indexs])

#n_2: number of persons (within the test dataset) ouside the subgorup with good credit status 
#N_2: number of persons outside the subgroup (within the test dataset) 
n_2 <- sum(((1-extent)*(whole_objective>0))[-indexs] )
N_2 <- sum((1-extent)[-indexs])


q <- sum(extent[indexs])*(n_1/N_1 -(n_1+ n_2)/(N_1+N_2))
# (empirical) Odds Ratio:
OR <- (n_1/(N_1 - n_1)) / (n_2/(N_2-n_2))
p <- n_1/N_1
p0 <- (n_1 +n_2)/(N_1 + N_2)


D_n <- n_1/sum(whole_objective[-indexs]>0) -  n_1_0/sum(whole_objective[-indexs] <0)
X <- rbind(c(n_1, N_1-n_1),c(n_2,N_2-n_2))
fisher.test(X,alternative="greater")

## result for vc =99

Fisher's Exact Test for Count Data

data:  X
p-value = 0.006136
alternative hypothesis: true odds ratio is greater than 1
95 percent confidence interval:
 1.27749     Inf
sample estimates:
odds ratio 
  2.096563 




######
VC   |   training: D_n   | q  | OR   

Inf  |

250  |

99  |  0.2823673 |       57.976      |  23.64688   ||| 0.04447904 | 17.16891| 1.892788






