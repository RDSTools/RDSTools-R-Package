## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  echo = FALSE,
  collapse = TRUE,
  comment = "#>"
)
library(RDSTools)
library(microbenchmark)
library(ggplot2)
library(dplyr)
library(latex2exp)

## -----------------------------------------------------------------------------
A1 <- RDSsize(s=10, c=3, maxWave=9, rr=0.4, bruteMC=FALSE, tol=0.025)
A2 <- RDSsize(s=10, c=3, maxWave=9, rr=0.4, bruteMC=TRUE)

## -----------------------------------------------------------------------------
microbenchmark(
  A1 = RDSsize(s=10, c=3, maxWave=9, rr=0.4, bruteMC=FALSE, tol=0.025),
  A2 = RDSsize(s=10, c=3, maxWave=9, rr=0.4, bruteMC=TRUE),
  times=10
)

## -----------------------------------------------------------------------------
B <- RDSsize(s=10, c=3, maxWave=3, c(0.3, 0.2, 0.1), bruteMC=FALSE, tol=0.025)

## -----------------------------------------------------------------------------
round(nprobw(A1, n=210), 3) # recruit 200 more individuals besides 10 seeds

## -----------------------------------------------------------------------------
round(nprobw(A2, n=210), 3) # recruit 200 more individuals besides 10 seeds

## -----------------------------------------------------------------------------
round(nprobw(B, n=15), 3) # recruit 5 more individuals besides 10 seeds
round(nprobw(B, n=50), 3) # recruit 40 more individuals besides 10 seeds

## -----------------------------------------------------------------------------
plot_survival_prob <- function(P_tau_list){
  P_tau <- data.frame(Wave=1:length(P_tau_list), PMF=P_tau_list)
  P_tau <- P_tau %>% mutate(CDF=cumsum(PMF), CCDF=1-CDF)
  print(ggplot(P_tau, aes(x=Wave, y=CCDF)) +
    geom_point() +
    geom_line(linetype=2) +
    scale_y_continuous(breaks=seq(0, 1, by=.1), 
                       limits=c(min(0.9, min(P_tau$CCDF)), 1)) +
    xlab('Wave, w') +
    ylab('') +
    scale_x_continuous(breaks=1:length(P_tau_list), minor_breaks=NULL) +
    theme_minimal() +
    theme(panel.grid.minor.y = element_blank(),
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5)) +
    ggtitle(TeX('$Pr(\\tau > w)$')))
}

# Design A (with theoretical results) 
plot_survival_prob(P_tau_list=A1[[1]])

# Design A (with empirical results) 
plot_survival_prob(P_tau_list=A2[[1]])

# Design B
plot_survival_prob(P_tau_list=B[[1]])

## -----------------------------------------------------------------------------
plot_sample_size <- function(x){
  info <- data.frame(Wave=as.character(), Zk=as.integer(), 
                     PMF=as.double(), CCDF=as.double())
  for (i in 2:length(x)){
    info <- rbind(info, cbind(Wave=i-1, x[[i]]))
  }
  colnames(info) <- c('Wave', 'Size', 'PMF', 'CCDF')
  info$Wave <- paste("Wave", info$Wave)
  print(ggplot(info, aes(x=Size, y=CCDF)) +
    facet_wrap(~Wave, scales="free") +
    geom_point(size=0.5) +
    xlab('n') +
    ylab('') +
    theme_minimal() +
    theme(panel.grid.minor.y = element_blank(),
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5)) +
    ggtitle(TeX('Pr( Accumulated sample size (including seeds) $\\geq n | k$-th wave)')))
}

# Design A (with theoretical results) 
plot_sample_size(A1)

# Design A (with empirical results)
plot_sample_size(A2)

# Design B 
plot_sample_size(B)


## ----echo=FALSE,message=FALSE-------------------------------------------------
df_new = RDSdata(data = RDSToolsToyData,
                   unique_id = "ID",
                   redeemed_coupon = "CouponR",
                   issued_coupon = c("Coupon1",
                                     "Coupon2",
                                     "Coupon3"),
                   degree = "Degree")


## ----echo=FALSE,message=FALSE-----------------------------------------------------------------------------------------
options(width = 120) 

## ---------------------------------------------------------------------------------------------------------------------
head(df_new)
str(df_new)

## ----error=TRUE-------------------------------------------------------------------------------------------------------
try({
#Artificially create an NA in the 'ID' column
df = RDSToolsToyData # Use RDSToolsToyData
df$ID[1]<-NA
df_new = RDSdata(data = df,
                 unique_id = "ID",
                 redeemed_coupon = "CouponR",
                 issued_coupon = c("Coupon1",
                                   "Coupon2",
                                   "Coupon3"))
})

## ----echo=T-----------------------------------------------------------------------------------------------------------
df_new = RDSdata(data = RDSToolsToyData,
                   unique_id = "ID",
                   redeemed_coupon = "CouponR",
                   issued_coupon = c("Coupon1",
                                     "Coupon2",
                                     "Coupon3"),
                   zero_degree = "mean", # change the imputation method here 
                   NA_degree = "mean", # and here (if necessary)
                   degree = "Degree")

## ----echo=T-----------------------------------------------------------------------------------------------------------
summary(df_new$DEGREE_IMP) 

## ----echo=T-----------------------------------------------------------------------------------------------------------
summary(df_new$Degree)

## ----results='hide',message=FALSE,warning=FALSE-----------------------------------------------------------------------
library(ggraph)
library(igraph)

## ---------------------------------------------------------------------------------------------------------------------
df_new = RDSdata(data = RDSToolsToyData,
                   unique_id = "ID",
                   redeemed_coupon = "CouponR",
                   issued_coupon = c("Coupon1",
                                     "Coupon2",
                                     "Coupon3"),
                   zero_degree = "mean",
                   NA_degree = "mean",
                   degree = "Degree")
df_network<-subset(df_new, S_ID == '13')
df_network$R_ID <- ifelse(is.na(df_network$R_ID), df_network$S_ID, df_network$R_ID)

graph <- graph_from_edgelist(as.matrix(df_network[,c('R_ID','ID')]),directed = TRUE)

ggraph(graph, layout = "nicely") +
  geom_edge_link(aes(start_cap = label_rect(node1.name), end_cap = label_rect(node2.name)), 
                 arrow = arrow(type = "closed", length = unit(2, 'mm')), 
                 lineend = "butt") +
  geom_node_point(size = 2) +
  geom_node_text(aes(label = name), nudge_y = 0.5,vjust = -0.4, hjust = 0.5)

## ---------------------------------------------------------------------------------------------------------------------
df_sorted <- df_network[order(df_network$WAVE), ]
print(df_sorted)

## ----echo = T---------------------------------------------------------------------------------------------------------
rds_data = RDSdata(data = RDSToolsToyData,
                 unique_id = "ID",
                 redeemed_coupon = "CouponR",
                 issued_coupon = c("Coupon1",
                                   "Coupon2",
                                   "Coupon3"),
                 NA_degree = "hotdeck",
                 degree = "Degree")


## ----echo=T-----------------------------------------------------------------------------------------------------------
RDSmean(x = Age, data = rds_data,  var.est = 'naive')

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDSmean(x = Age, data = rds_data, weight = 'DEGREE_IMP', na.rm = F) 

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDSmean(x = Age, data = rds_data,   
               weight = 'DEGREE_IMP', 
               var.est = 'chain1',
               resample.n = 1000)

## ----echo = T---------------------------------------------------------------------------------------------------------
RDSmean(Age, data = rds_data, weight ="DEGREE_IMP", var.est = 'Salganik')

## ----echo=T-----------------------------------------------------------------------------------------------------------
rds_data$Sex <- as.factor(rds_data$Sex)
rds_data$Race <- as.factor(rds_data$Race)
varlist<-c('Race', 'Sex') 

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDSmean_chr <- function(v, data, ...) {
  stopifnot(is.character(v), length(v) == 1)
  do.call("RDSmean", c(list(x = as.name(v), data = data), list(...)))
}

tabs <- lapply(varlist, function(v) {
  out <- capture.output({
    obj <- RDSmean_chr(v, data = rds_data, na.rm=T) # change the function arguments here 
  }, type = "output")
  out <- obj
  
  tab <- out$results
  data.frame(variable = v, level = rownames(tab), tab,
             row.names = NULL, check.names = FALSE)
})

out <- do.call(rbind, tabs)%>%
  mutate(var = paste0(variable, level))%>%
  select(var,Mean,SE)
out

## ----echo=T-----------------------------------------------------------------------------------------------------------
rds_data$Sex = as.factor(rds_data$Sex) # make sure to convert to factor variable
RDStable(x = Sex, data = rds_data)

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDStable(x = Sex, data = rds_data, var.est = 'chain1', resample.n=100)

## ----echo=T-----------------------------------------------------------------------------------------------------------
rds_data$Race = as.factor(rds_data$Race)
RDStable(x = Sex, y = Race, data = rds_data, var.est = 'chain1', resample.n=100, margins = 1) # row totals

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDStable_chr <- function(v, data, ...) {
  stopifnot(is.character(v), length(v) == 1)
  do.call("RDStable", c(list(x = as.name(v), data = data), list(...)))
}

varlist<-c('Race', 'Sex') 

tabs <- lapply(varlist, function(v) {
  out <- capture.output({
    obj <- RDStable_chr(v, data = rds_data)
  }, type = "output")
  out <- obj
  
  tab <- cbind(mean = out$results$prop_table, SE = out$results$se_table)
  data.frame(variable = v, level = rownames(tab), tab,
             row.names = NULL, check.names = FALSE)
})

out <- do.call(rbind, tabs)%>%
  mutate(var = paste0(variable, level))%>%
  select(var,mean,SE)
out # The results should be equal to the output from `RDSmean`. 

## ----echo=T-----------------------------------------------------------------------------------------------------------
RDSlm(data = rds_data, 
                     formula = Age~Sex, 
                     weight = 'inverse_weight',
                     var.est = 'chain1',
                     resample.n = 1000)

## ----echo=T-----------------------------------------------------------------------------------------------------------
options(warn = -1) # to supress warnings
RDSlm(data = rds_data, 
                     formula = Sex~Age, 
                     weight = 'inverse_weight', 
                     var.est = 'chain1', 
                     resample.n = 100)


## ----echo=T-----------------------------------------------------------------------------------------------------------
#function(respondent_id, seed_id,
#                     recruiter_id, seed,
#                     type, resample.n, data.cov)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 res_uni1 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                    recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                    type='tree_uni1', resample.n=1)
 res_uni1 = merge(res_uni1, rds_data, by = 'ID')
 table(res_uni1$SEED)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 res_uni2 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                    recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                    type='tree_uni2', resample.n=1)
 res_uni2 = merge(res_uni2, rds_data, by = 'ID')
 table(res_uni2$SEED)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 results_bi1 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                       recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                       type='tree_bi1', resample.n=1)
 results_bi1 = merge(results_bi1, rds_data, by = 'ID')
 table(results_bi1$SEED)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 results_bi2 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                       recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                       type='tree_bi2', resample.n=1)
 results_bi2 = merge(results_bi2, rds_data, by = 'ID')
 table(results_bi2$SEED)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 res_chain1 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                      recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                      type='chain1', resample.n=1)
 res_chain1 = merge(res_chain1, rds_data, by = 'ID')
 table(res_chain1$SEED)

## ----echo=T-----------------------------------------------------------------------------------------------------------
 ############################################# chain boostrap 2
 res_chain2 = RDSboot(respondent_id = rds_data$ID, seed_id = rds_data$S_ID,
                      recruiter_id = rds_data$R_ID, seed = rds_data$SEED,
                      type='chain2', resample.n=1)
 res_chain2 = merge(res_chain2, rds_data, by = 'ID')
 table(res_chain2$SEED)

## ----echo =T, fig.width=5, fig.height=4.5-----------------------------------------------------------------------------
RDSnetgraph(rds_data, Sex, title = 'Recruitment Chain by Sex',
  vertex_size_seed = 12,
  vertex_size = 8,
  edge_width = 3,
  legend_cex = 1.6,
  legend_pt_cex = 2.5,
  color = c('red', 'blue')) # controls the group colors

## ----echo=T-----------------------------------------------------------------------------------------------------------
#rds_data_subset = rds_data[which(rds_data$S_ID == 8),] # seed 8 is selected
#
#p_wave0 = RDSmap(rds_data2, Latitude, Longitude,
#              wave = c(0),  seed_color = "red", seed_radius = 3,
#              recruit_color = "darkred", recruit_radius = 3, line_color = "black",
#              line_weight = 1, line_type = '5,6', legend = TRUE,
#              legend_title = "Seed Only") 

#p_wave0_13 = RDSmap(rds_data2, Latitude, Longitude,
#              wave = c(0:13),  seed_color = "red", seed_radius = 3,
#              recruit_color = "darkred", recruit_radius = 3, line_color = "black",
#              line_weight = 1, line_type = '5,6', legend = TRUE,
#              legend_title = "Seed and Recruits") 

## ----echo = F, out.width="80%", fig.cap="Geographic spread of recruitment"--------------------------------------------
knitr::include_graphics("RDSmap picture.png")

