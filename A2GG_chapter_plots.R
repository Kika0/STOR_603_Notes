library(tidyverse)
library(latex2exp)
library(gridExtra)
library(sf)
library(tmap)
library(evd)
library(LaplacesDemon)
library(xtable)

theme_set(theme_bw())
theme_replace(
  panel.spacing = unit(2, "lines"),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  strip.background = element_blank(),
  panel.border = element_rect(colour = "black", fill = NA) )
folder_name <- "../Documents/A2GG_chapter/"
file.sources = list.files(pattern="*helpers.R")
sapply(file.sources,source,.GlobalEnv)

# 1. HT simulation illustration ----------------------------------------------
set.seed(123)
N <- 500
v <- 0.9
sims <- generate_Y(N=N) %>% link_log(dep=0.7) %>%
  apply(c(1,2),FUN=frechet_laplace_pit) %>% as.data.frame()
pe <- par_est(df=sims_tau,v=v,given=1,margin = "Normal", method="sequential2",keef_constraints = c(1,2))
Y_given1extreme <- sims %>% filter(Y1>quantile(Y1,v))
Y1 <- Y_given1extreme$Y1
Y2 <- Y_given1extreme$Y2
# calculate observed residuals
Z2 <- (Y2-pe$a[1]*Y1)/(Y1^pe$b[1])
# sample from the observed residuals
Nsim <- 50000
z <- sample(Z2, size = Nsim, replace = TRUE)
Zstar <- data.frame(Z2 = z) # without noise
Zstar1 <- data.frame(Z2 = z+ rnorm(n=Nsim,mean=0,sd=density(Z2)$bw))
# simulate Y1
Y1_gen <- -log(2*(1-v)) + rexp(Nsim)
Gen_Y1 <- data.frame(Y1=Y1_gen)
Gen_Y1$Y2 <- pe$a[1]*Y1_gen + Y1_gen^pe$b[1] *Zstar[,1]
Gen_Y1$sim <- "model"
Gen_Y11 <- data.frame(Y1=Y1_gen)
Gen_Y11$Y2 <- pe$a[1]*Y1_gen + Y1_gen^pe$b[1] *Zstar1[,1]
Gen_Y11$sim <- "model"
Gen_orig <- rbind(Gen_Y1,Y_given1extreme %>% dplyr::select(Y1,Y2) %>% mutate(sim=rep("original_laplace",n=N*(1-v)))) |> mutate(sim=factor(sim,levels=c("original_laplace","model")))
Gen_orig1 <- rbind(Gen_Y11,Y_given1extreme %>% dplyr::select(Y1,Y2) %>% mutate(sim=rep("original_laplace",n=N*(1-v)))) |> mutate(sim=factor(sim,levels=c("original_laplace","model")))
tmp <- rbind(Gen_orig |> mutate("empdens"="a"),Gen_orig1 |> mutate("empdens"="b")) 
p <- ggplot(tmp) + geom_point(aes(x=Y1,y=Y2,col=sim),alpha=0.3,size=0.1) + facet_wrap("empdens",labeller=as_labeller(c("a"="Empirical distribution","b"="Kernel smoothed distribution"))) +
  scale_color_manual(name = "",values = c("original_laplace"="black","model" = "#C11432"),labels = c("Observed","Simulated"))+ geom_point(data=Y_given1extreme,aes(x=Y1,y=Y2),size=0.3)+
  labs(x=TeX("$Y_1$"),y=TeX("$Y_2$"),col="") + theme(aspect.ratio = 1) +
  guides(color = guide_legend(override.aes = list(alpha = 1,size=0.2))) + geom_vline(xintercept=-log(2*(1-v)),linetype="dashed")
plot_name <- "HT_simulation_illustration"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=4)
# p <- ggplot() +
#   geom_point(data=Gen_Y1,mapping = aes(x=Y1,y=Y2),alpha=0.5,col = "#C11432") + coord_fixed() + geom_point(data=Y_given1extreme,mapping=aes(x=Y1,Y2), alpha = 1) 


# 2. A2GG illustration -------------------------------------------------------
df <- data.frame(matrix(nrow=0,ncol=3))
names(df) <- c("AGG_sample", "param","sim")
thetas <- data.frame("mu"=rep(0,4),"sigl"=c(1/2,1,1/2,1),"sigu"=c(1,1,1,1),
                     "deltal"=c(2,2,1,1),"deltau"=c(2,2,2,2))
x <- seq(-5,5,0.05)
N <- length(x)
for (i in 1:nrow(thetas)) {
  df <-   rbind(df,data.frame("AGG_sample"=AGG_density(x=x,theta=as.numeric(thetas[i,])),
                              "param"=paste0(thetas[i,2],",",thetas[i,3],",",thetas[i,4],",",thetas[i,5]),
                              "sim"=i))
}
df <- df %>% mutate(sim=as.factor(sim))
p <- ggplot(df,aes(x=rep(seq(-5,5,0.05),4),y=AGG_sample,color=sim)) + geom_line(linewidth=1,alpha=0.7) + xlim(c(-5,5)) +
  scale_color_manual(name="Left tail\nparameters",
                     labels=c(TeX(paste0("$\\sigma_l=",thetas[1,2],", \\delta_l=$",thetas[1,4])),
                              TeX(paste0("$\\sigma_l=",thetas[2,2],", \\delta_l=$",thetas[2,4])),
                              TeX(paste0("$\\sigma_l=",thetas[3,2],", \\delta_l=$",thetas[3,4])),
                              TeX(paste0("$\\sigma_l=",thetas[4,2],", \\delta_l=$",thetas[4,4]))),
                     breaks=c(1,2,3,4),
                     values=c("#C11432","#66A64F","#FDD10A","#009ADA")) +
  labs(x=TeX("$x$"),y=TeX("$f_{A_2GG} (x)$"))
plot_name <- "A2GG_density_illustration"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=4)

# 3. Illustration of limiting form for logistic distribution residuals ---------
x <- seq(-10,5,length.out=500)
thetas <- c(0.25,0.5,0.75)
df1 <- df2 <- data.frame(matrix(nrow=0,ncol=3))
names(df1) <- names(df2) <- c("G", "param","sim")

N <- length(x)
for (i in 1:length(thetas)) {
  df1 <-   rbind(df1,data.frame("G"=G_laplace(z=x,a=thetas[i]),
                              "param"=paste0(thetas[i]),
                              "sim"=i))
  df2 <-   rbind(df2,data.frame("G"=g_laplace(z=x,a=thetas[i]),
                               "param"=paste0(thetas[i]),
                               "sim"=i))
}
df1 <- df1 |> mutate(sim=factor(sim))
df2 <- df2 |> mutate(sim=factor(sim))
p1 <- ggplot(df1,aes(x=rep(x,3),y=G,color=sim) )+ geom_line(linewidth=1,alpha=0.7) + xlim(c(-10,5)) +
  scale_color_manual(name="Parameter\nvalue",
                     labels=c(TeX(paste0("$\\gamma=",thetas[1])),
                              TeX(paste0("$\\gamma=",thetas[2])),
                              TeX(paste0("$\\gamma=",thetas[3]))),
                     values=c("#C11432","#66A64F","#009ADA"),guide="none") +
  labs(x=TeX("$z$"),y=TeX("$G(z)$"))
p2 <- ggplot(df2,aes(x=rep(x,3),y=G,color=sim) )+ geom_line(linewidth=1,alpha=0.7) + xlim(c(-10,5)) +
  scale_color_manual(name="Parameter\nvalue",
                     labels=c(TeX(paste0("$\\gamma=",thetas[1])),
                              TeX(paste0("$\\gamma=",thetas[2])),
                              TeX(paste0("$\\gamma=",thetas[3]))),
                     values=c("#C11432","#66A64F","#009ADA")) +
  labs(x=TeX("$z$"),y=TeX("$g(z)$"))
plot_name <- "G_z_cdf_density"
p <- grid.arrange(p1,p2,ncol=2)
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=4)

# 5.1 simulation study ---------------------------------------------------------
# set all parameters
thetas <- data.frame("mu"=rep(0,12),"sigl"=c(rep(c(0.25,0.5,0.25),n=4)),"sigu"=c(rep(c(0.5,0.5,0.5),n=4)),
                     "deltal"=c(rep(c(2,2,1.5),n=4)),"deltau"=c(rep(c(1,1,1.5),n=4)))
thetas[7,c(2,3,4,5)] <- thetas[7,c(3,2,5,4)] # switch to avoid too heavy upper tail
thetas[8,c(2,3,4,5)] <- thetas[8,c(3,2,5,4)] # switch to avoid too heavy upper tail
thetas[c(7,8,9),1] <- -0.5
#thetas[c(7,8),5] <- 2.5
#thetas <- thetas*2
#ab <- c(0.5,0.25) # set alpha and beta
ab <- data.frame("a"=rep(c(0.5,0.5,1,0),each=3),"b"=rep(c(0.5,0.25,0,0),each=3))
p <- list()
set.seed(1234)
for (i in 1:nrow(thetas)) { 
abpar <- as.numeric(ab[i,]) # set norming parameters
Zpar <- as.numeric(thetas[i,]) # set A2GG residual parameters
# simulate from HT model
Y1_gen <- -log(2*(1-v)) + rexp(Nsim)
Gen_Y1 <- data.frame(Y1=Y1_gen)
Gen_Y1$Y2 <- abpar[1]*Y1_gen + Y1_gen^abpar[2] *qAGG(p=runif(Nsim),theta=Zpar)
print(c(max(Gen_Y1$Y1),max(Gen_Y1$Y2)))
print(max(Gen_Y1$Y1)>max(Gen_Y1$Y2))
print(min(Gen_Y1$Y2))
if (max(Gen_Y1$Y1) < max(Gen_Y1$Y2)) {x <- "#C11432"} else {x <- "black"}
p[[i]] <- ggplot(Gen_Y1) + geom_point(aes(x=Y1,y=Y2),col=x) + ylim(c(-1,12)) + xlim(c(3.8,12)) +
  geom_vline(xintercept=-log(2*(1-v)),linetype="dashed") +
  # geom_text(x=11,y=6.5,label=paste0("Scale and shape\nparameters")) +
  # geom_text(x=11,y=5,label=TeX(paste0("$\\alpha=",abpar[1]))) +
  # geom_text(x=11,y=4,label=TeX(paste0("$\\beta=",abpar[2]))) +
  # geom_text(x=11,y=3,label=TeX(paste0("$\\sigma_l=",Zpar[2]))) +
  # geom_text(x=11,y=2,label=TeX(paste0("$\\sigma_u=",Zpar[3]))) +
  # geom_text(x=11,y=1,label=TeX(paste0("$\\delta_l=",Zpar[4]))) +
  # geom_text(x=11,y=0,label=TeX(paste0("$\\delta_u=",Zpar[5]))) +
  labs(x=TeX("$Y_1$"),y=TeX("$Y_2$")) + coord_fixed(ratio=1) + ggtitle(paste0("Case ",i))
}
#plot_name <- paste0("Y1_Y2_",Zpar[2],"_",Zpar[3],"_",Zpar[4],"_",Zpar[5])
plot_name <- paste0("Y1_Y2_diff_A2GG_new1")
pall <- grid.arrange(p[[1]],p[[2]],p[[3]],p[[4]],p[[5]],p[[6]],p[[7]],p[[8]],p[[9]],p[[10]],p[[11]],p[[12]],ncol=3)
ggsave(pall,filename=paste0(folder_name,plot_name,".png"),width=15,height=15)
ggsave(pall,filename=paste0(folder_name,plot_name,".pdf"),width=15,height=15)

# set parameter values
Nsim <- 500 # sample size
Nrep <- 1000 # number of replications
v <- 0.99 # conditioning quantile threshold
armse2 <- armse3 <- brmse2 <- brmse3 <- abias2 <- abias3 <- armse1 <- brmse1 <- abias1 <-  c() 
set.seed(123)
for (i in 1:nrow(thetas)) {
  a2 <- b2 <- a3 <- b3 <- a1 <- b1 <- c()
for (Nrepi in 1:Nrep) {
# 1. simulate from HT model ---------------------------------------------------
abpar <- as.numeric(ab[i,]) # set norming parameters
Zpar <- as.numeric(thetas[i,]) # set A2GG residual parameters
Y1_gen <- -log(2*(1-v)) + rexp(Nsim)
Gen_Y1 <- data.frame(Y1=Y1_gen)
Gen_Y1$Y2 <- abpar[1]*Y1_gen + Y1_gen^abpar[2] *qAGG(p=runif(Nsim),theta=Zpar)
print(c(max(Gen_Y1$Y1),max(Gen_Y1$Y2)))
print(max(Gen_Y1$Y1)>max(Gen_Y1$Y2))
print(min(Gen_Y1$Y2))
# 2. estimate HT method a and b-------------------------------------------------
pe <- par_est(df=Gen_Y1,v=NA,given=1,margin = "Normal", method="sequential2",keef_constraints = 0)
a2 <- append(a2,pe$a)
b2 <- append(b2,pe$b)
# 3. estimate A2GG method a and b-----------------------------------------------
Y1 <- Gen_Y1[,1]
Y2 <- Gen_Y1[,2]
init_par <- c(0.8,0.2)
opt <- optim(fn=NLL_AGG_onestep,x=data.frame(Y1,Y2),mu_hat=Zpar[1],sigl_hat = Zpar[2], sigu_hat = Zpar[3], deltal_hat = Zpar[4], deltau_hat = Zpar[5],par=init_par,control=list(maxit=2000))
a3 <- append(a3,opt$par[1])
b3 <- append(b3,opt$par[2])
# 1. estimate HT method fixed mean and variance -------------------------------
opt <- optim(fn=NLL_AGG_onestep,x=data.frame(Y1,Y2),mu_hat=AGG_mean(theta=Zpar),sigl_hat = sqrt(2*AGG_variance(theta = Zpar)), sigu_hat = sqrt(2*AGG_variance(theta = Zpar)), deltal_hat = 2, deltau_hat = 2,par=init_par,control=list(maxit=2000))
a1 <- append(a1,opt$par[1])
b1 <- append(b1,opt$par[2])
}

# calculate root mean square error
print(paste0("RMSE for alpha is ",round(sqrt(mean((a2 - ab[i,1])^2)),3)," for Heffernan and Tawn (2004) method and ",
round(sqrt(mean((a3 - ab[i,1])^2)),3), " for known residual parameters"))
print(paste0("RMSE for beta is ",round(sqrt(mean((b2 - ab[i,1])^2)),3)," for Heffernan and Tawn (2004) method and ",
       round(sqrt(mean((b3 - ab[i,1])^2)),3), " for known residual parameters"))
# record rmse
armse2 <- append(armse2,sqrt(mean((a2 - ab[i,1])^2)))
armse3 <- append(armse3,sqrt(mean((a3 - ab[i,1])^2)))
brmse2 <- append(brmse2,sqrt(mean((b2 - ab[i,2])^2)))
brmse3 <- append(brmse3,sqrt(mean((b3 - ab[i,2])^2)))
armse1 <- append(armse1,sqrt(mean((a1 - ab[i,1])^2)))
brmse1 <- append(brmse1,sqrt(mean((b1 - ab[i,2])^2)))

# record bias
abias2 <- append(abias2,mean(a2 - ab[i,1]))
abias3 <- append(abias3,mean(a3 - ab[i,1]))
abias1 <- append(abias1,mean(a1 - ab[i,1]))


# plot estimates --------------------------------------------------------------
tmp3 <- rbind(data.frame(a=a2,b=b2,"method"="G"),data.frame(a=a1,b=b1,"method"="G0"),data.frame(a=a3,b=b3,"method"="A2GG")) %>% mutate("iteration"=rep(1:Nrep,3)) |> mutate(method=factor(method,levels=c("G","G0","A2GG")))
plot_a <- function(tmp) { ggplot(tmp) + 
    geom_density(aes(x=a,fill=method),alpha=0.5)+
    xlab(TeX("${\\alpha}$")) +
    ylab("Kernel smoothed density") + 
    scale_fill_manual(values = c("G" = "#009ADA","G0"="#66A64F" ,"A2GG" = "#C11432"),labels = c("G"=TeX("Method $G$"),"G0"=TeX("Method $G_0$") ,"A2GG"=TeX("Method $A_2GG_0$"))) + theme(axis.text.y = element_text(angle = 90, vjust = 0.5),legend.title=element_blank()) + labs(col="") + xlim(c(0,1))
}
p1 <- plot_a(tmp=tmp3)
# plot_name <- paste0("plot_alpha_density_HT_A2GG_case_",i)
# ggsave(p1,filename=paste0(folder_name,plot_name,".png"),width=10,height=6) 
# ggsave(p1,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6) 

plot_b <- function(tmp) { ggplot(tmp) + 
    geom_density(aes(x=b,fill=method),alpha=0.5)+
    xlab(TeX("${\\beta}$")) +
    ylab("Kernel smoothed density") + 
    scale_fill_manual(values = c("G" = "#009ADA","G0"="#66A64F" , "A2GG" = "#C11432"),labels = c("G"=TeX("Method $G$"),"G0"=TeX("Method $G_0$") ,"A2GG"=TeX("Method $A_2GG_0$")))  + theme(axis.text.y = element_text(angle = 90, vjust = 0.5),legend.title=element_blank()) + labs(col="") + xlim(c(0,1))
}
p2 <- plot_b(tmp=tmp3)
# plot_name <- paste0("plot_beta_density_HT_A2GG")
# ggsave(p2,filename=paste0(folder_name,plot_name,".png"),width=10,height=6) 
# ggsave(p2,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6) 
pall <- grid.arrange(p1+guides(fill="none"),p2 + theme(legend.position=c("inside"),legend.position.inside = c(0.75,0.55)),ncol=2)
plot_name <- paste0("plot_alpha_beta_density_HT_A2GG_case_",i)
ggsave(pall,filename=paste0(folder_name,plot_name,".png"),width=12,height=5) 
ggsave(pall,filename=paste0(folder_name,plot_name,".pdf"),width=12,height=5) 

# plot alpha, beta and beta hedgehog plot
plot_ab <- function(tmp) { ggplot(tmp) + 
    geom_line(aes(x=a,y=b,group=iteration),linewidth=0.1)+
    geom_point(aes(x=a,y=b,col=method),size=0.3)+
    xlab(TeX("${\\alpha}$")) + ylim(c(0,1)) + xlim(c(-0.1,1)) +
    ylab(TeX("${\\beta}$")) + geom_point(aes(x=ab[i,1],y=ab[i,2]),shape=4) +
    scale_color_manual(values = c("G" = "#009ADA","G0"="#66A64F" , "A2GG" = "#C11432"),labels = c("G"=TeX("Method $G$"),"G0"=TeX("Method $G_0$") ,"A2GG"=TeX("Method $A_2GG_0$")))  + theme(axis.text.y = element_text(angle = 90, vjust = 0.5),legend.title=element_blank()) + labs(col="") + xlim(c(0,1))
}
p <- plot_ab(tmp=tmp3) 
plot_name <- paste0("plot_ab_HT_A2GG_case_",i)
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=6,height=4) 
#ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6) 
library(png)
# load .png image
img <- readPNG(paste0(folder_name,plot_name,".png"))
# save as pdf
pdf(paste0(folder_name,plot_name,".pdf"),width=6,height=4)
grid::grid.raster(img)
dev.off()
}

# save bias and rmse in a table
#tmp <- data.frame(abias2,abias3,armse2,armse3,brmse2,brmse3)
tmp1 <- data.frame(abias2,abias1,abias3) # table of bias
tmp2 <- data.frame(armse2,armse1,armse3,brmse2,brmse1,brmse3) # table of rmse

# 5.2. simulation study --------------------------------------------------------
load("data_processed/paramest.rda",verbose=TRUE)
tmp <- tmp |> rowid_to_column() |> mutate("iteration"=rep(1:100,each=100))
tmp <- tmp |> mutate("case_ID"=paste0(iteration,"_",given,"_",res))
tmp2 <- 
tmp1 <- (tmp |> filter(method=="AGG"))
tmp1 <- tmp1[rep(1:nrow(tmp1),n=5),]
tmp <- tmp |> mutate(AICd=-AIC+tmp1$AIC) |> filter(!method %in% c("AGG"))
pAIC <- ggplot(tmp) + geom_boxplot(aes(y=AICd,x=res,col=method)) + geom_hline(aes(yintercept =0),linetype="dashed") +facet_wrap(~given,nrow=1) + scale_color_manual(values=c("Normal"="#070707","GenGaus"="#C11432","AGGdelta"="#009ADA","AGGsig"="#66A64F"),labels = c("Normal"="Gaussian","GenGaus"="Generalised Gaussian","AGgdelta"="AGGdelta","AGGsig"="AGG")) + labs(x="j",y=TeX("AIC difference from A$_2$GG"),col="")
plot_name <- "A2GG_AIC1"
ggsave(pAIC,filename=paste0(folder_name,plot_name,".png"),width=15,height=4)
ggsave(pAIC,filename=paste0(folder_name,plot_name,".pdf"),width=15,height=4)
pAIC <- ggplot(tmp |> filter(!method %in% "Normal")) + geom_boxplot(aes(y=AICd,x=res,col=method)) + geom_hline(aes(yintercept =0),linetype="dashed") +facet_wrap(~given,nrow=1) + scale_color_manual(values=c("Normal"="#070707","GenGaus"="#C11432","AGGdelta"="#009ADA","AGGsig"="#66A64F"),labels = c("Normal"="Gaussian","GenGaus"="Generalised Gaussian","AGgdelta"="AGGdelta","AGGsig"="AGG")) + labs(x="j",y=TeX("AIC difference from A$_2$GG"),col="")
plot_name <- "A2GG_AIC2"
ggsave(pAIC,filename=paste0(folder_name,plot_name,".png"),width=15,height=4)
ggsave(pAIC,filename=paste0(folder_name,plot_name,".pdf"),width=15,height=4)

#tmpsum <- tmp %>% filter(given=="1") %>% mutate(ite=rep(1:100,each=20))%>% mutate(dependence=factor(abs(as.numeric(given)-as.numeric(res)))) %>% group_by(given,res,ite) %>% slice(which.min(AIC)) %>% group_by(method,dependence) %>% summarise(count=n()) %>% arrange(-count)
tmpsum <- tmp %>% mutate(dependence=factor(abs(as.numeric(given)-as.numeric(res)))) %>% group_by(case_ID) %>% slice(which.min(AIC)) %>% group_by(method,dependence) %>% summarise(count=n()) %>% arrange(-count)

#tmp %>% filter(given=="1") %>% group_by(method) %>% summarise(sum=sum(AIC)) %>% arrange(sum)

pAICcount <- ggplot(tmpsum) + geom_bar(aes(x=reorder(method,-count),y=count,fill=dependence),position="stack",stat="identity")+ scale_fill_manual(values=c("1"="#070707","2"="#C11432","3"="#009ADA","4"="#66A64F","5"="#FDD10A")) + scale_x_discrete(labels = c("Normal"="Gaussian","GenGaus"="Generalised Gaussian","AGgdelta"="AGGdelta","AGGsig"="AGG","AGG"=TeX("A$_2$GG"))) +
  labs(x="Distribution for residual margins",y="Count",fill="Dependence\nlag") 

plot_name <- "A2GG_AICcount1"
ggsave(pAICcount,filename=paste0(folder_name,plot_name,".png"),width=8,height=4)
ggsave(pAICcount,filename=paste0(folder_name,plot_name,".pdf"),width=8,height=4)
