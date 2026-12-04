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
  labs(x=TeX("$Y_1$"),y=TeX("$Y_2$"),col="") + theme(aspect.ratio = 1)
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

