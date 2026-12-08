library(tidyverse)
library(latex2exp)
library(gridExtra)
library(sf)
library(tmap)
library(evd)
library(LaplacesDemon)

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

# 5. simulation study --------------------------------------------------------


load("data_processed/paramest.rda",verbose=TRUE)
pAIC <- ggplot(tmp) + geom_boxplot(aes(y=AIC,x=res,col=method)) + facet_wrap(~given,nrow=1) + scale_color_manual(values=c("Normal"="#070707","GenGaus"="#C11432","AGGdelta"="#009ADA","AGGsig"="#66A64F","AGG"="#FDD10A"),labels = c("Normal"="Gaussian","GenGaus"="Generalised Gaussian","AGgdelta"="AGGdelta","AGGsig"="AGG","AGG"=TeX("A$_2$GG"))) + labs(x="j",col="")
plot_name <- "A2GG_AIC"
ggsave(pAIC,filename=paste0(folder_name,plot_name,".png"),width=15,height=4)
ggsave(pAIC,filename=paste0(folder_name,plot_name,".pdf"),width=15,height=4)

tmpsum <- tmp %>% filter(given=="1") %>% mutate(ite=rep(1:100,each=20))%>% mutate(dependence=factor(abs(as.numeric(given)-as.numeric(res)))) %>% group_by(given,res,ite) %>% slice(which.min(AIC)) %>% group_by(method,dependence) %>% summarise(count=n()) %>% arrange(-count)

tmp %>% filter(given=="1") %>% group_by(method) %>% summarise(sum=sum(AIC)) %>% arrange(sum)

pAICcount <- ggplot(tmpsum) + geom_bar(aes(x=reorder(method,-count),y=count,fill=dependence),position="stack",stat="identity")+ scale_fill_manual(values=c("1"="#070707","2"="#C11432","3"="#009ADA","4"="#66A64F","5"="#FDD10A")) + scale_x_discrete(labels = c("Normal"="Gaussian","GenGaus"="Generalised Gaussian","AGgdelta"="AGGdelta","AGGsig"="AGG","AGG"=TeX("A$_2$GG"))) +
  labs(x="Distribution for residual margins",y="Count",fill="Dependence\nlevel") 

plot_name <- "A2GG_AICcount"
ggsave(pAICcount,filename=paste0(folder_name,plot_name,".png"),width=8,height=4)
ggsave(pAICcount,filename=paste0(folder_name,plot_name,".pdf"),width=8,height=4)
