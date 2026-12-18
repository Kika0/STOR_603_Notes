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
load("data_processed/spatial_helper.RData", verbose = TRUE)
load("data_processed/data_mod_Lap.RData",verbose = TRUE)
load("data_processed/temperature_data.RData",verbose = TRUE) # for data_mod and data_mod_Lap
folder_name <- "../Documents/spatial_chapter/"
df_sites <- df_sites[,1:12]

c13 <- c(
  "#C11432", "#74499C", # red
           "#66A64F",
"#0047AB",
           "#FF7F00", # orange
           "black", "#007191",
           "#FB9A99", # lt pink
           "#009ADA",
           "darkturquoise", "green1", 
           "darkorange4","#F6A7B8"
)

chi_sites <- function(j,i,u=0.9){
  if (i==j) {return(NA)}
  sum(data_mod[,j][data_mod[,i]>quantile(data_mod[,i],u)]>quantile(data_mod[,i],u))/nrow(data_mod) /(1-u)
}

chi_bar_sites <- function(j,i,u=0.9){
  if (i==j) {return(NA)}
P_uv <-  sum(data_mod[,j][data_mod[,i]>quantile(data_mod[,i],u)]>quantile(data_mod[,i],u))/nrow(data_mod)
#  chiu <- 2 - log(P_uv)/log(u)
return(2*log(1-u)/log(P_uv)-1)
  
  ## calculate chibar
#  P_uv <- mean((U > u)*(V > u))
#  chibaru <- 2*log(1 - u)/log(P_uv) - 1
}

u <- 0.9
Birm_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,1],u=u)
Gla_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,2],u=u)
Lon_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,3],u=u)

# 1. plot of chi as a map -----------------------------------------------------
tmp <- xyUK20_sf %>% mutate(Birm_chi,Gla_chi,Lon_chi)
cond_site_names <- names(df_sites)[1:3]
title_map <- ""
misscol <- "aquamarine"
legend_text_size <- 0.7
point_size <- 0.6
legend_title_size <- 1.2
lims <- c(0,1)
nrow_facet <- 1
p1 <- tm_shape(tmp) + tm_dots(fill="Lon_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"))) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show = FALSE,frame=FALSE) + tm_title(text="London") 
p2 <- tm_shape(tmp) + tm_dots(fill="Birm_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"))) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show= FALSE,frame=FALSE) + tm_title(text="Birmingham") 
p3 <- tm_shape(tmp) + tm_dots(fill="Gla_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show = TRUE,frame=FALSE) + tm_title(text="Glasgow") 
tmap_save(tmap_arrange(p1,p2,p3,ncol=3),filename=paste0(folder_name,"chi_selected_sites",u*100,".png"),height=6,width=8)
tmap_save(tmap_arrange(p1,p2,p3,ncol=3),filename=paste0(folder_name,"chi_selected_sites_",u*100,".pdf"),height=6,width=8)

# 1. plot of chi against distance from the conditioning site ------------------
Birmingham <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,1],],xyUK20_sf) %>%
                                  units::set_units(km)))
Birmingham[df_sites[3,1]] <- NA
Glasgow <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,2],],xyUK20_sf) %>%
                               units::set_units(km)))
Glasgow[df_sites[3,2]] <- NA
London <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,3],],xyUK20_sf) %>%
                              units::set_units(km)))
London[df_sites[3,3]] <- NA

tmp1 <- tmp %>% mutate(Birmingham,Glasgow,London)
tmp2 <- data.frame("cond_site_dist"=rep(NA,length(Birm_chi)*3),"chi"=rep(NA,length(Birm_chi)*3),"cond_site"=rep(NA,length(Birm_chi)*3))
tmp2$chi <- tmp1 %>% pivot_longer(cols=c(Birm_chi,Gla_chi,Lon_chi)) %>% pull(value)
tmp2$cond_site_dist <- tmp1 %>% pivot_longer(cols=c(Birmingham,Glasgow,London)) %>% pull(value)
tmp2$cond_site <- tmp1 %>% pivot_longer(cols=c(Birmingham,Glasgow,London)) %>% pull(name)
tmp2 <- tmp2 %>% mutate("cond_site"=factor(tmp2$cond_site,levels=c("London","Birmingham","Glasgow")))

ui <- c(0.9,0.95,0.99)
tmp3 <- data.frame("Birmingham"=numeric(),"Glasgow"=numeric(),"London"=numeric(),"u"=numeric())
for (u in ui) {
  Birm_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,1],u=u)
  Gla_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,2],u=u)
  Lon_chi <- sapply(1:ncol(data_mod),FUN=chi_sites,i=df_sites[3,3],u=u)
  tmp3 <- rbind(tmp3,data.frame("Birmingham"=Birm_chi,"Glasgow"=Gla_chi,"London"=Lon_chi,"u"=u) )
}
tmp4 <- tmp3 %>% pivot_longer(c(Birmingham,Glasgow,London),names_to = "cond_site",values_to="chi")
tmp5 <- tmp4 %>% mutate("cond_site_dist"=rep(tmp2$cond_site_dist,length(ui)))
tmp5 <- tmp5 %>% mutate("u"=factor(u,levels=c(ui))) %>% mutate(cond_site=factor(cond_site,levels=c("London","Birmingham","Glasgow")))
point_size <- 0.5
p <- ggplot(tmp5) + geom_point(aes(x=cond_site_dist,y=chi,col=u),size=point_size) + facet_wrap(~factor(cond_site)) + ylim(c(0,1)) + labs(x="Distance from conditioning site [km]",y=TeX("$\\chi_u$"),col=TeX("$u$")) + scale_color_manual(values=c("#009ADA","#033EB3","#090262"))
plot_name <- "chi_scatterplot_selected_sites"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=3)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=3)

# repeat for chi bar ---------------------------------------------------------
u <- 0.9
Birm_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,1],u=u)
Gla_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,2],u=u)
Lon_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,3],u=u)

# 1. plot of chi as a map -----------------------------------------------------
tmp <- xyUK20_sf %>% mutate(Birm_chi,Gla_chi,Lon_chi)
cond_site_names <- names(df_sites)[1:3]
title_map <- ""
misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.6
  legend_title_size <- 1.2
  lims <- c(0,1)
  nrow_facet <- 1
  p1 <- tm_shape(tmp) + tm_dots(fill="Lon_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show = FALSE,frame=FALSE) + tm_title(text="London") 
  p2 <- tm_shape(tmp) + tm_dots(fill="Birm_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show=FALSE,frame=FALSE) + tm_title(text="Birmingham") 
  p3 <- tm_shape(tmp) + tm_dots(fill="Gla_chi",fill.scale = tm_scale_continuous(limits=lims,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\chi_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show = TRUE,frame=FALSE) + tm_title(text="Glasgow") 
  tmap_save(tmap_arrange(p1,p2,p3,ncol=3),filename=paste0(folder_name,"chi_bar_selected_sites",u*100,".png"),height=6,width=8)
  tmap_save(tmap_arrange(p1,p2,p3,ncol=3),filename=paste0(folder_name,"chi_bar_selected_sites_",u*100,".pdf"),height=6,width=8)
  
  # 1. plot of chi against distance from the conditioning site ------------------
  Birmingham <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,1],],xyUK20_sf) %>%
                                    units::set_units(km)))
  Birmingham[df_sites[3,1]] <- NA
  Glasgow <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,2],],xyUK20_sf) %>%
                                 units::set_units(km)))
  Glasgow[df_sites[3,2]] <- NA
  London <- as.numeric(unlist(st_distance(xyUK20_sf[df_sites[3,3],],xyUK20_sf) %>%
                                units::set_units(km)))
  London[df_sites[3,3]] <- NA
  
  tmp1 <- tmp %>% mutate(Birmingham,Glasgow,London)
  tmp2 <- data.frame("cond_site_dist"=rep(NA,length(Birm_chi)*3),"chi"=rep(NA,length(Birm_chi)*3),"cond_site"=rep(NA,length(Birm_chi)*3))
  tmp2$chi <- tmp1 %>% pivot_longer(cols=c(Birm_chi,Gla_chi,Lon_chi)) %>% pull(value)
  tmp2$cond_site_dist <- tmp1 %>% pivot_longer(cols=c(Birmingham,Glasgow,London)) %>% pull(value)
  tmp2$cond_site <- tmp1 %>% pivot_longer(cols=c(Birmingham,Glasgow,London)) %>% pull(name)
  tmp2 <- tmp2 %>% mutate("cond_site"=factor(tmp2$cond_site,levels=c("London","Birmingham","Glasgow")))
  
  ui <- c(0.9,0.95,0.99)
  tmp3 <- data.frame("Birmingham"=numeric(),"Glasgow"=numeric(),"London"=numeric(),"u"=numeric())
  for (u in ui) {
    Birm_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,1],u=u)
    Gla_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,2],u=u)
    Lon_chi <- sapply(1:ncol(data_mod),FUN=chi_bar_sites,i=df_sites[3,3],u=u)
    tmp3 <- rbind(tmp3,data.frame("Birmingham"=Birm_chi,"Glasgow"=Gla_chi,"London"=Lon_chi,"u"=u) )
  }
  tmp4 <- tmp3 %>% pivot_longer(c(Birmingham,Glasgow,London),names_to = "cond_site",values_to="chi")
  tmp5 <- tmp4 %>% mutate("cond_site_dist"=rep(tmp2$cond_site_dist,length(ui)))
  tmp5 <- tmp5 %>% mutate("u"=factor(u,levels=c(ui))) %>% mutate(cond_site=factor(cond_site,levels=c("London","Birmingham","Glasgow")))
  point_size <- 0.5
  p <- ggplot(tmp5) + geom_point(aes(x=cond_site_dist,y=chi,col=u),size=point_size) + facet_wrap(~factor(cond_site)) + ylim(c(0,1)) + labs(x="Distance from conditioning site [km]",y=TeX("$\\bar{\\chi}_u$"),col=TeX("$u$")) + scale_color_manual(values=c("#009ADA","#033EB3","#090262"))
  plot_name <- "chi_bar_scatterplot_selected_sites"
  ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=3)
  ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=3)

# 1. chi outliers for Birmingham ----------------------------------------------
# try as a function of longitude and latitude
coastal_point <- function(grid) {
  sapply(1:nrow(grid),FUN = function(i) {sum(as.vector(st_distance(grid[i,],grid))<20500)<5 & grid$lat[i]+2*grid$lon[i]>48.5})
}
point_size <- 0.3
cp <- coastal_point(grid = xyUK20_sf) 
cp[df_sites[3,5]] <- FALSE
t3 <- tm_shape(cbind(xyUK20_sf,data.frame(cp))) + tm_dots(fill="cp",fill.scale = tm_scale_categorical(values=c("FALSE"="black","TRUE"="#C11432")),size=point_size, fill.legend = tm_legend(title="")) +  tm_layout(legend.position=c("right","top"),legend.height = 10,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show=FALSE,frame=FALSE) + tm_title(text="East coast")
tmp6 <- data.frame("cp"=cp,"Birm_chi"=Birm_chi,"Birm_dist"=Birmingham)
p <- ggplot(tmp6) + geom_point(aes(x=Birm_dist,y=Birm_chi,col=cp)) + scale_color_manual(values=c("black","#C11432"),labels=c( "Not East coast","East coast"),name="") + labs(x="Distance from conditioning site [km]",y=TeX("$\\chi_u$"))
p1 <- grid.arrange(tmap_grob(t3),p,ncol=2,nrow=1,widths=c(1.2,2))
plot_name <- "chi_bar_scatterplot_Birmingham_east_coast"
ggsave(p1,filename=paste0(folder_name,plot_name,".png"),width=10,height=4)
ggsave(p1,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=4)

# 1. illustrate maps of conditioning sites
uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index <- as.numeric(df_sites[3,1:12])
sites_name<- names(df_sites)[1:12]
# plot these points on a map
uk_diag <- uk_diag %>% mutate(sites12=NA)
uk_diag$sites12[sites_index] <- sites_name
legend_text_size <- 0.72
Birm_point <- xyUK20_sf[sites_index[1],]
t1 <- tm_shape(uk_diag) + tm_dots("sites12",size=0.5,fill.scale = tm_scale_categorical(label.na="",values=c13[1:12]),fill.legend = tm_legend(title="",frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) + tm_title(text="12 conditioning sites") + tm_shape(Birm_point) + tm_dots(shape=1,size=1)

# identify diagonal sites Birmingham-London
site_start <- (df_sites %>% dplyr::select(Birmingham))[3,1]
site_end <- (df_sites %>% dplyr::select(London))[3,1]
uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index_diagonal <- c(192,174,156,157,137,138,118,100) # first is Birmingham and last is London
site_name_diagonal <- c("Birmingham", paste0("diagonal",1:(length(sites_index_diagonal)-2)),"London")
# plot these points on a map
uk_diag <- uk_diag %>% mutate(sites_diagonal=factor(case_match(siteID,c(site_start) ~ "Birmingham",c(site_end)~"London",sites_index_diagonal[2:(length(site_name_diagonal)-1)]~"diagonal_sites")))
t2 <- tm_shape(uk_diag) + tm_dots("sites_diagonal",size=0.5,fill.scale = tm_scale_categorical(values=c("Birmingham"="#C11432","London" = "#009ADA", "diagonal_sites" = "#FDD10A"))) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show=FALSE,frame=FALSE) + tm_title(text="Birmingham to London") 

# identify diagonal sites Birmingham-Cromer
site_start <- (df_sites %>% dplyr::select(Birmingham))[3,1]
site_end <- (df_sites %>% dplyr::select(Cromer))[3,1]
uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index_diagonal <- c(192,193,194,195,196,197,218,219,220,221,242,263) # first is Birmingham and last is Cromer
site_name_diagonal <- c("Birmingham", paste0("diagonal",1:(length(sites_index_diagonal)-2)),"Cromer")
# plot these points on a map
uk_diag <- uk_diag %>% mutate(sites_diagonal=factor(case_match(siteID,c(site_start) ~ "Birmingham",c(site_end)~"Cromer",sites_index_diagonal[2:(length(site_name_diagonal)-1)]~"diagonal_sites")))
t3 <- tm_shape(uk_diag) + tm_dots("sites_diagonal",size=0.5,fill.scale = tm_scale_categorical(values=c("Birmingham"="#C11432","Cromer" = "#66A64F", "diagonal_sites" = "#FDD10A"))) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,legend.show=FALSE,frame=FALSE) + tm_title(text="Birmingham to Cromer") 

plot_name <- "cond_sites_illustration"
tmap_save(tmap_arrange(t1,t2,t3,ncol=3),filename=paste0(folder_name,plot_name,".png"),height=6,width=8)
tmap_save(tmap_arrange(t1,t2,t3,ncol=3),filename=paste0(folder_name,plot_name,".pdf"),height=6,width=8)

# 2. plot of illustration of marginal transform -------------------------------
Birm_temp <- data_mod_temp[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp <- data_mod_temp[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
tmp <- data.frame(Birm_temp,Gla_temp) %>% mutate(year5=factor(rep(seq(1980,2075,by=5),each=90*5)),obsmod="CPM_data")
# include also observed data
Birm_temp <- data_obs_all[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp <- data_obs_all[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
tmp1 <- data.frame(Birm_temp,Gla_temp) %>% mutate(year5=factor(rep(seq(1960,2020,by=5),each=92*5)[1:length(Birm_temp)]),obsmod="observed")
tmp2 <- rbind(tmp,tmp1) %>% mutate(year5=factor(year5,levels=seq(1960,2075,by=5)))
names(tmp2)[1:2] <- c("Birmingham","Glasgow")
tmp3 <- tmp2 %>% pivot_longer(c(Birmingham,Glasgow),names_to="site",values_to = "temp")
p <- ggplot(tmp3) + geom_boxplot(aes(x=year5,y=temp,fill=obsmod)) + facet_wrap(~site) + scale_fill_manual(values=c("#C11432","black"),labels=c("CPM data","Observed data")) + labs(fill="",x="",y=TeX("Temperature ($^\\circ C$)"))
plot_name <- "CPM_observed_Birmingham_Glasgow"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=16,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=16,height=4)

Birm_temp <- data_mod_Lap[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp <- data_mod_Lap[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
tmp <- data.frame(Birm_temp,Gla_temp) %>% mutate(year5=factor(rep(seq(1980,2075,by=5),each=90*5)),obsmod="Laplace")
data_mod_Lap_star <- as.data.frame((data_mod_Lap %>% apply(c(2),FUN=row_number))/(nrow(data_mod_Lap)+1)) %>% apply(c(1,2),FUN=unif_laplace_pit) %>% as.data.frame()
Birm_temp <- data_mod_Lap_star[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp <- data_mod_Lap_star[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
tmp1 <- data.frame(Birm_temp,Gla_temp) %>% mutate(year5=factor(rep(seq(1980,2075,by=5),each=90*5)),obsmod="double_Laplace")
tmp2 <- rbind(tmp,tmp1) %>% mutate(year5=factor(year5,levels=seq(1960,2075,by=5)))
names(tmp2)[1:2] <- c("Birmingham","Glasgow")
tmp3 <- tmp2 %>% pivot_longer(c(Birmingham,Glasgow),names_to="site",values_to = "temp")
tmp3 <- tmp3 %>% mutate(obsmod=factor(obsmod,levels=c("Laplace", "double_Laplace")))
p <- ggplot(tmp3) + geom_boxplot(aes(x=year5,y=temp,fill=obsmod)) + facet_wrap(~site) + scale_fill_manual(values=c("#009ADA","#66A64F"),labels=c("Laplace","Double Laplace"))  + labs(fill="",x="",y="Temperature (Laplace scale)")
plot_name <- "CPM_Laplace_Birmingham_Glasgow"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=16,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=16,height=4)

# 2.2 threshold map illustration ----------------------------------------------
# see end of simon_stationary_dataPIT.R for this plot

# 2.3 illustration of projections ---------------------------------------------
# see RSC_plots.R for this plot

# A.1 plot comparing Laplace and double Laplace Birmingham and Glasgow ------
Birm_temp_Lap <- data_mod_Lap[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp_Lap <- data_mod_Lap[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
Birm_temp <- data_mod_Lap_star[,(df_sites %>% dplyr::select(Birmingham))[3,1]]
Gla_temp <- data_mod_Lap_star[,(df_sites %>% dplyr::select(Glasgow))[3,1]]
tmp4 <- rbind(data.frame("site"="Birmingham","data_Lap"=Birm_temp_Lap,"double_Lap"=Birm_temp),data.frame("site"="Glasgow","data_Lap"=Gla_temp_Lap,"double_Lap"=Gla_temp))
p <- ggplot(tmp4) + geom_point(aes(x=double_Lap,y=data_Lap,col=site)) + geom_abline(slope=1,intercept=0,linetype="dashed") + scale_color_manual(values=c("#C11432", "#74499C")) + labs(x="Double Laplace",y="Laplace",col="Conditioning site")
plot_name <- "DoubleLaplace_Laplace_Birmingham_Glasgow"
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=6,height=4)
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=6,height=4)

# 5.2 plots -------------------------------------------------------------------
# load("data_processed/est_all.RData",verbose=TRUE) # old grid observed data estimates
# load("data_processed/paramest.rda",verbose=TRUE) # multivariate results 
# load("data_processed/alphaspatial.RData",verbose=TRUE) # estimates without Keef constraints on old grid

# plot alpha and beta against distance
#load estimates with keef constraints
#load("data_processed/N9000_sequential2_AGG_all12sites90.RData",verbose=TRUE)
sites_selection <- c("Birmingham","Glasgow","London", "Inverness","Lancaster","Cromer")
#sites_selection <- names(df_sites)[!(names(df_sites) %in% c("Birmingham","Glasgow","London", "Inverness","Lancaster","Cromer"))]
if ("Birmingham" %in% sites_selection) {
  site_plot_name <- ""
} else {site_plot_name <- "_not"}

tmp <- data.frame("b_keef"=est_all_sf$b,"given"=est_all_sf$given,"res"=est_all_sf$res,"cond_site"=est_all_sf$cond_site)
tmp <- tmp %>% mutate(cond_site=factor(cond_site)) %>% dplyr::filter(cond_site %in% sites_selection) |> arrange(cond_site)

# repeat estimates no keef constraints
#spatial_par_est(data_Lap = data_mod_Lap,cond_sites = df_sites,dayshift = 0,v=q,Ndays_season = 90,title = paste0("all12sites_nokeef",q*100),keef=0)
# load these estimates
load("data_processed/N9000_sequential2_AGG_all12sites_nokeef90.RData",verbose=TRUE)
df_sites <- df_sites[ , order(names(df_sites))]
# calculate distance from the conditioning site
get_cond_site_distance <- function(i, grid = xyUK20_sf,sites=df_sites) {
  cond_site_index <- get_site_index(i)
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index,],grid)%>%
                                        units::set_units(km)))
  return(dist_cond_site)
}
dij <- unlist(lapply(1:ncol(df_sites),FUN=get_cond_site_distance))
est_all_sf <- est_all_sf %>% dplyr::filter(cond_site %in% names(df_sites)) |> arrange(cond_site) %>% mutate("dij"=dij)
tmp1 <- est_all_sf %>% dplyr::filter(cond_site %in% sites_selection) |> arrange(cond_site)

tmp2 <- data.frame("a"=tmp1$a,"cond_site"=tmp1$cond_site,"b"=tmp1$b,"b_keef"=tmp$b_keef,"dij"=tmp1$dij)
point_size <- 0.3
# split by two sets of three
p1 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[1:3])) + geom_point(aes(x=dij,y=a,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\alpha$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[1:3]])
p2 <- ggplot(tmp2|> dplyr::filter(cond_site %in% sites_selection[4:6])) + geom_point(aes(x=dij,y=a,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\alpha$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[4:6]])
margin = theme(plot.margin = unit(c(0.5,1,0.5,0.5), "cm"))
p3 <- grid.arrange(grobs = lapply(list(p1,p2), "+", margin),ncol=2)
p4 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[1:3])) + geom_point(aes(x=dij,y=b,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\beta$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[1:3]]) + ylim(c(0,1))
p5 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[4:6])) + geom_point(aes(x=dij,y=b,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\beta$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[4:6]]) + ylim(c(0,1))
p6 <- grid.arrange(grobs = lapply(list(p4,p5), "+", margin),ncol=2)
plot_name <- paste0("alpha_scatterplot",site_plot_name,"_selected_sites")
ggsave(p3,filename=paste0(folder_name,plot_name,".png"),width=13,height=4)
ggsave(p3,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=4)
plot_name <- paste0("beta_scatterplot",site_plot_name,"_selected_sites")
ggsave(p6,filename=paste0(folder_name,plot_name,".png"),width=13,height=4)
ggsave(p6,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=4)
# plot alpha and beta values on a map
pa <- pb <- list()
for (i in 1:length(sites_selection)) {
title_map <- sites_selection[i]
misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.4
  legend_title_size <- 0.9
  limsa <- c(0,1)
  limsb <- c(0,1)
  nrow_facet <- 1
  a <- tmp2 %>% dplyr::filter(cond_site %in% sites_selection[i]) %>% pull(a)
  b <- tmp2 %>% dplyr::filter(cond_site %in% sites_selection[i]) %>% pull(b)
  estsf <- cbind(xyUK20_sf, data.frame("a"=a,"b"=b))

  pa[[i]] <- tm_shape(estsf) + tm_dots(fill="a",fill.scale = tm_scale_continuous(limits=limsa,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\alpha$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 13,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==2)) + tm_title(text=title_map) 
  pb[[i]] <- tm_shape(estsf) + tm_dots(fill="b",fill.scale = tm_scale_continuous(limits=limsb,values="brewer.blues",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\beta$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 13,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==2)) + tm_title(text=title_map) 

}
pall <- tmap_arrange(pa[[1]],pb[[1]],pa[[2]],pb[[2]],pa[[3]],pb[[3]],pa[[4]],pb[[4]],pa[[5]],pb[[5]],pa[[6]],pb[[6]],ncol=4)
plot_name <- paste0("alpha_beta",site_plot_name,"_selected_sites") # change for different site selection
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=15,width=13)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=15,width=13)

# compare beta without and with Keef constraints using a density plot
tmp3 <- rbind(data.frame(a=na.omit(tmp2$a),b=na.omit(tmp2$b),"method"="aoriginal"),data.frame(a=na.omit(tmp2$a),b=na.omit(tmp2$b_keef),"method"="new")) %>% mutate("iteration"=rep(1:length(na.omit(tmp2$a)),2),"cond_site"=rep(tmp2$cond_site[!is.na(tmp2$a)],2))
plot_ab <- function(tmp) { ggplot(tmp) + 
    geom_density(aes(x=b,fill=method),alpha=0.5)+
    xlab(TeX("${\\beta}$")) +
    ylab("Kernel smoothed density") + 
    scale_fill_manual(values = c("aoriginal" = "#009ADA", "new" = "#C11432"),labels = c("Without constraints","With Keef constraints"))  + theme(axis.text.y = element_text(angle = 90, vjust = 0.5),legend.title=element_blank()) + labs(col="") + facet_wrap(~cond_site,ncol=3)  + xlim(c(0,1))
}
p <- plot_ab(tmp=tmp3)
plot_name <- paste0("plot_density_b_nokeef_keef",site_plot_name,"_selected")
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=6) 
ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6) 

# plot alpha, beta and beta with Keef constraints on a map hedgehog plot
plot_ab <- function(tmp) { ggplot(tmp) + 
    geom_line(aes(x=a,y=b,group=iteration),linewidth=0.1)+
    geom_point(aes(x=a,y=b,col=method),size=0.3) +
    xlab(TeX("${\\alpha}$")) +
    ylab(TeX("${\\beta}$")) + 
    scale_color_manual(values = c("aoriginal" = "#009ADA", "new" = "#C11432"),labels = c("Without constraints","With Keef constraints")) + coord_fixed() + theme(axis.text.y = element_text(angle = 90, vjust = 0.5)) + labs(col="") + facet_wrap(~cond_site,ncol=3) +ylim(c(0,1)) + xlim(c(0,1)) 
}
p <- plot_ab(tmp=tmp3)
plot_name <- paste0("plot_ab_nokeef_keef",site_plot_name,"_selected")
ggsave(p,filename=paste0(folder_name,plot_name,".png"),width=10,height=6) 
#ggsave(p,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6) 
library(png)
# load .png image
img <- readPNG(paste0(folder_name,plot_name,".png"))
# save as pdf
pdf(paste0(folder_name,plot_name,".pdf"),width=10,height=6)
grid::grid.raster(img)
dev.off()

# map beta values with Keef constraints
pb <- list()
for (i in 1:length(sites_selection)) {
  title_map <- sites_selection[i]
  misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.4
  legend_title_size <- 0.9
  limsa <- c(0,1)
  limsb <- c(0,1)
  nrow_facet <- 1
  b <- tmp2 %>% dplyr::filter(cond_site %in% sites_selection[i]) %>% pull(b_keef)
  estsf <- cbind(xyUK20_sf, data.frame("a"=a,"b"=b))
  pb[[i]] <- tm_shape(estsf) + tm_dots(fill="b",fill.scale = tm_scale_continuous(limits=limsb,values="brewer.blues",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\beta$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==length(sites_selection))) + tm_title(text=title_map) 
  
}
pall <- tmap_arrange(pb[[1]],pb[[2]],pb[[3]],pb[[4]],pb[[5]],pb[[6]],ncol=6)
plot_name <- paste0("beta_keef",site_plot_name,"_selected_sites") 
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=6,width=16)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=6,width=16)
# plot also for the rest of the sites by changing site selection above

# estimate parameters at temporal lags
#spatial_par_est(data_Lap = data_mod_Lap,cond_sites = df_sites,dayshift = c(-3:3),v=q,Ndays_season = 90,title = paste0("all12sites_keef_temporal",q*100),keef=c(1,2),res_margin = "Normal")

#load estimates
load("data_processed/N9000_sequential2_Normal_all12sites_keef_temporal90.RData",verbose=TRUE)

# map alpha and beta at different temporal lags for Birmingham ----------------
pa <- pb <- list()
tit_day <- c("days","days","day","days","day","days","days")
for (i in 1:length(unique(est_all_sf$tau))) {
  title_map <- paste0(unique(est_all_sf$tau)[i]," ",tit_day[i])
  misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.4
  legend_title_size <- 0.9
  limsa <- c(0,1)
  limsb <- c(0,1)
  nrow_facet <- 1
  a <- est_all_sf %>% dplyr::filter(cond_site %in% sites_selection[1],tau %in% unique(est_all_sf$tau)[i]) %>% pull(a)
  b <- est_all_sf %>% dplyr::filter(cond_site %in% sites_selection[1],tau %in% unique(est_all_sf$tau)[i]) %>% pull(b)
  estsf <- cbind(xyUK20_sf, data.frame("a"=a,"b"=b))
  pa[[i]] <- tm_shape(estsf) + tm_dots(fill="a",fill.scale = tm_scale_continuous(limits=limsb,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\alpha$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i == length(unique(est_all_sf$tau)))) + tm_title(text=title_map) 
  pb[[i]] <- tm_shape(estsf) + tm_dots(fill="b",fill.scale = tm_scale_continuous(limits=limsb,values="brewer.blues",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\beta$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i == length(unique(est_all_sf$tau)))) + tm_title(text=title_map) 
  
}
pall <- tmap_arrange(pa[[1]],pa[[2]],pa[[3]],pa[[4]],pa[[5]],pa[[6]],pa[[7]],pb[[1]],pb[[2]],pb[[3]],pb[[4]],pb[[5]],pb[[6]],pb[[7]],ncol=7)
plot_name <- paste0("alpha_beta_keef_temporal_Birmingham",site_plot_name,"_selected")
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=12,width=18)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=12,width=18)

# calculate max tau and corresponding alpha value ----------------------------
est_all_sf <- est_all_sf |> dplyr::filter(cond_site %in% sites_selection) 
alpha_max <- tau_max <- cond_site <- c()
for (i in 1:length(sites_selection)) {
  for (j in 1:nrow(xyUK20_sf)) {
 alpha_max <- append(alpha_max,est_all_sf |> st_drop_geometry() %>% dplyr::filter(cond_site==sites_selection[i],site_index==j) %>% dplyr::select(a) %>%  pull() %>% max())
 tau_max <- append(tau_max,if (is.na(alpha_max[length(alpha_max)]))  {factor(NA,levels=unique(est_all_sf$tau))} else{unique(est_all_sf$tau)[est_all_sf |> st_drop_geometry() %>% filter(cond_site==sites_selection[i],site_index==j) %>% dplyr::select(a) %>%  pull() %>% which.max()]})
 cond_site <- append(cond_site,sites_selection[i])
  }
}
#    est_all_max <- cbind(est_all_max,data.frame(max_map, max_time))
#   names(est_all_max)[c(ncol(est_all_max)-1,ncol(est_all_max))]<- c(condmodel_params[k],paste0(condmodel_params[k],"_tau"))

#  est_all_m[(n_sites*(i-1)+1):(n_sites*i),] <- est_all_max %>% mutate(cond_site=names(df_sites)[i])
tmp4 <- cbind(est_all_sf |> dplyr::filter(tau==0) |> dplyr::select(),data.frame("alpha_max"=alpha_max, "tau_max" = tau_max,"cond_site"=cond_site)) 
# map max alpha and corresponding tau
palpha_max <- ptau_max <- list()
for (i in 1:length(sites_selection)) {
  title_map <- sites_selection[i]
  misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.4
  legend_title_size <- 0.9
  limsa <- c(0,1)
  limsb <- c(0,1)
  nrow_facet <- 1
  alpha_max <- tmp4 %>% dplyr::filter(cond_site %in% sites_selection[i]) %>% pull(alpha_max)
  tau_max <- tmp4 %>% dplyr::filter(cond_site %in% sites_selection[i]) %>% pull(tau_max)
  estsf <- cbind(xyUK20_sf, data.frame("alpha_max"=alpha_max,"tau_max"=tau_max))
  palpha_max[[i]] <- tm_shape(estsf) + tm_dots(fill="alpha_max",fill.scale = tm_scale_continuous(limits=limsb,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\alpha$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i == length(sites_selection))) + tm_title(text=title_map) 
  ptau_max[[i]] <- tm_shape(estsf) + tm_dots(fill="tau_max",fill.scale = tm_scale_ordinal(values="-brewer.rd_bu",labels=levels(tmp4$tau),value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\tau$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i == length(sites_selection))) + tm_title(text=title_map) 
  
}
pall <- tmap_arrange(palpha_max[[1]],palpha_max[[2]],palpha_max[[3]],palpha_max[[4]],palpha_max[[5]],palpha_max[[6]],ptau_max[[1]],ptau_max[[2]],ptau_max[[3]],ptau_max[[4]],ptau_max[[5]],ptau_max[[6]],ncol=6)
plot_name <- paste0("alpha_max_tau_keef_temporal",site_plot_name,"_selected_sites")
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=12,width=16)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=12,width=16)

# calculate q_p and the associated return period
cond_sites <- c("Birmingham","Inverness","Cromer")
load("data_processed/N9000_sequential2_Normal_all12sites_keef_temporal90.RData",verbose=TRUE)
tmp <- est_all_sf %>% filter(cond_site %in% cond_sites)
y0999 <- unif_laplace_pit(0.999)
q025 <- q050 <- q075 <- numeric()
for (tau_i in 1:length(unique(tmp$tau))) {
  tmp_tau <- tmp |> dplyr::filter(tau==unique(tmp$tau)[tau_i])
  for (i in 1:(nrow(tmp)/length(unique(tmp$tau)))) {
  cond_site. <- tmp_tau$given[i]
  if (is.na(cond_site.)) {
    q025 <- append(q025,NA)
    q050 <- append(q050,NA)
    q075 <- append(q075,NA)
    
  } else {
    sims_tau <- shift_time(sims=data_mod_Lap,cond_site=cond_site.,tau=as.numeric(as.character((unique(tmp$tau)[tau_i]))))
    # filter value of a and b
    a <- as.numeric(tmp_tau$a[i])
    b <- as.numeric(tmp_tau$b[i])
    # find residual variable and cond. variable
    res_site <- tmp_tau$res[i]
    Y1_Y2 <- sims_tau %>% dplyr::filter(sims_tau[,cond_site.]>quantile(sims_tau[,cond_site.],q))
    # calculate Y1 and Yj
    Y1 <- as.numeric(Y1_Y2[,cond_site.])
    Y2 <- as.numeric(Y1_Y2[,res_site])
    # calculate observed residuals
    z <- (Y2-a*Y1)/(Y1^b)
    # calculate q025 and q075
    q025 <- append(q025,a*y0999+y0999^b*quantile(z,0.25))
    q050 <- append(q050,a*y0999+y0999^b*quantile(z,0.5))
    q075 <- append(q075,a*y0999+y0999^b*quantile(z,0.75))
  }
  }
}

tmp2 <- tmp |> arrange(tau) |>  mutate("q075"=q075) 
p <- tm_shape(tmp2) + tm_dots(fill="q075",fill.scale = tm_scale_continuous(values="brewer.blues",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\q_p$"),frame=FALSE)) +  tm_layout(legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE) +tm_facets_grid(rows="cond_site",columns="tau")
plot_name <- "q_p_075_temporal_selected_sites" # change for different site selection
tmap_save(p,filename=paste0(folder_name,plot_name,".png"),height=9,width=14)
tmap_save(p,filename=paste0(folder_name,plot_name,".pdf"),height=9,width=14)

#rp025 <- sapply(1:length(q025),function(i){1/(1-pgnorm(q=q025[i]))})
rp075 <- sapply(1:length(q075),function(i){1/(1-plaplace(q=q075[i]))})
tmp2 <- tmp2 %>% mutate("rp"=rp075)
p <- tm_shape(tmp2) + tm_dots(fill="rp",fill.scale = tm_scale_continuous(values="brewer.blues",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\rp_p$"),frame=FALSE)) +  tm_layout(legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE) +tm_facets_grid(rows="cond_site",columns="tau")
plot_name <- "return_period_temporal_selected_sites" # change for different site selection
tmap_save(p,filename=paste0(folder_name,plot_name,".png"),height=9,width=14)
tmap_save(p,filename=paste0(folder_name,plot_name,".pdf"),height=9,width=14)

# 5.2.3 Spatio-temporal analysis for Birmingham to London transect ------------
site_start <- (df_sites %>% dplyr::select(Birmingham))[3,1]
site_end <- (df_sites %>% dplyr::select(London))[3,1]
uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index_diagonal <- c(192,174,156,157,137,138,118,100) # first is Birmingham and last is London
site_name_diagonal <- c("Birmingham", paste0("diagonal",1:(length(sites_index_diagonal)-2)),"London")
#spatial_par_est(data_Lap = data_mod_Lap,cond_sites = sites_index_diagonal,cond_site_names = site_name_diagonal,dayshift = c(-3:3),v=q,Ndays_season = 90,title = paste0("diagonal12sites_keef_temporal",q*100),keef=c(1,2),res_margin = "Normal")
load("data_processed/N9000_sequential2_Normal_diagonal12sites_keef_temporal90.RData",verbose=TRUE) # temporary without keef constraints
p <- tm_shape(est_all_sf) + tm_dots(fill="a",fill.scale = tm_scale_continuous(values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\alpha$"),frame=FALSE,position = tm_pos_out("right", "center"))) +  tm_layout(legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE) +tm_facets_grid(rows="cond_site",columns="tau")
plot_name <- "alpha_map_Birmingham_London_temporal"
tmap_save(p,filename=paste0(folder_name,plot_name,".png"),height=16,width=12)
tmap_save(p,filename=paste0(folder_name,plot_name,".pdf"),height=16,width=12)

# 5.3 map of A2GG parameters for different sites ------------------------------
# estimates with keef constraints
#spatial_par_est(data_Lap = data_mod_Lap,cond_sites = df_sites,dayshift = 0,v=q,Ndays_season = 90,title = paste0("all12sites_keef",q*100),keef=c(1,2))
load("data_processed/N9000_sequential2_AGG_all12sites_keef90.RData",verbose=TRUE) # temporary without keef constraints
df_sites <- df_sites[ , order(names(df_sites))]
# calculate distance from the conditioning site
get_cond_site_distance <- function(i, grid = xyUK20_sf,sites=df_sites) {
  cond_site_index <- get_site_index(i)
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index,],grid)%>%
                                        units::set_units(km)))
  return(dist_cond_site)
}
dij <- unlist(lapply(1:ncol(df_sites),FUN=get_cond_site_distance))
est_all_sf <- est_all_sf %>% dplyr::filter(cond_site %in% names(df_sites)) |> arrange(cond_site) %>% mutate("dij"=dij)
tmp1 <- est_all_sf %>% dplyr::filter(cond_site %in% sites_selection) |> arrange(cond_site)

tmp2 <- tmp1 |> dplyr::select(mu_agg,sigl,sigu,deltal,deltau,cond_site)

pmu <- psigl <- psigu <- pdeltal <- pdeltau <- list()
for (i in 1:length(sites_selection)) {
  title_map <- sites_selection[i]
  misscol <- "aquamarine"
  legend_text_size <- 0.7
  point_size <- 0.4
  legend_title_size <- 0.9
  limsa <- c(0,1)
  limsb <- c(0,1)
  nrow_facet <- 1
  
  estsf <- tmp2 |> dplyr::filter(cond_site %in% sites_selection[i])
  limsmu <- c(min(tmp2$mu_agg,na.rm = TRUE),max(tmp2$mu_agg,na.rm = TRUE))
  limssigl <- c(min(tmp2$sigl,tmp2$sigu,na.rm = TRUE),max(tmp2$sigl,tmp2$sigu,na.rm = TRUE))
  limssigu <- c(min(tmp2$sigl,tmp2$sigu,na.rm = TRUE),max(tmp2$sigl,tmp2$sigu,na.rm = TRUE))
  limsdeltal <- c(min(tmp2$deltal,tmp2$deltau,na.rm = TRUE),4)
  limsdeltau <- c(min(tmp2$deltal,tmp2$deltau,na.rm = TRUE),4)
  
  # filter high values of delta
  estsf <- estsf |> dplyr::filter((deltal<limsdeltal[2] & deltau<limsdeltau[2]) |is.na(deltal) )
  pmu[[i]] <- tm_shape(estsf) + tm_dots(fill="mu_agg",fill.scale = tm_scale_continuous(limits=limsmu,values="-brewer.rd_bu",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\mu$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==6)) + tm_title(text=title_map) 
  psigl[[i]] <- tm_shape(estsf) + tm_dots(fill="sigl",fill.scale = tm_scale_continuous(limits=limssigl,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_l$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==6)) + tm_title(text=title_map) 
  psigu[[i]] <- tm_shape(estsf) + tm_dots(fill="sigu",fill.scale = tm_scale_continuous(limits=limssigu,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==6)) + tm_title(text=title_map) 
  pdeltal[[i]] <- tm_shape(estsf) + tm_dots(fill="deltal",fill.scale = tm_scale_continuous(limits=limsdeltal,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\delta_l$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==6)) + tm_title(text=title_map) 
  pdeltau[[i]] <- tm_shape(estsf) + tm_dots(fill="deltau",fill.scale = tm_scale_continuous(limits=limsdeltau,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\delta_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=(i==6)) + tm_title(text=title_map) 

}
pall <- tmap_arrange(pmu[[1]],pmu[[2]],pmu[[3]],pmu[[4]],pmu[[5]],pmu[[6]],
                     psigl[[1]],psigl[[2]],psigl[[3]],psigl[[4]],psigl[[5]],psigl[[6]],
                     psigu[[1]],psigu[[2]],psigu[[3]],psigu[[4]],psigu[[5]],psigu[[6]],
                     pdeltal[[1]],pdeltal[[2]],pdeltal[[3]],pdeltal[[4]],pdeltal[[5]],pdeltal[[6]],
                     pdeltau[[1]],pdeltau[[2]],pdeltau[[3]],pdeltau[[4]],pdeltau[[5]],pdeltau[[6]],ncol=6)
plot_name <- paste0("AGG_separate",site_plot_name,"_selected_sites_keef") # change for different site selection
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=24,width=20)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=24,width=20)

est_all_sf |> dplyr::filter(!(cond_site %in% sites_selection)) |>  summary()
est_all_sf |> dplyr::filter((cond_site %in% sites_selection)) |> dplyr::filter(!(deltal<limsdeltal[2] & deltau<limsdeltau[2]) |is.na(deltal) )  |>  summary()

# 6.1 iterative delta estimates ----------------------------------------------
# load estimates
load("data_processed/iterative_delta_estimates.RData",verbose=TRUE)
deltal <- deltau <-  c()
for (i in 1:12) {
  deltal[i] <- result[[i]]$deltal_ite[1]
  deltau[i] <- result[[i]]$deltau_ite[1]
}
# save constants
deltal_con <- mean(deltal)
deltau_con <- mean(deltau)
load("data_processed/spatial_helper.RData", verbose = TRUE)
df_sites <- df_sites[,1:12]
deltaldf <- cbind(data.frame(value=deltal),as.data.frame(t(df_sites))) %>% mutate(parameter="deltal")
deltaudf <- cbind(data.frame(value=deltau),as.data.frame(t(df_sites))) %>% mutate(parameter="deltau")
deltasf <- st_as_sf(rbind(deltaldf,deltaudf),coords =c(2:3))
# plot deltas on a spatial scale
st_crs(deltasf) <- st_crs(est_all_sf)
t <- tm_shape(est_all_sf) + tm_dots(size=0.2,fill_alpha=0.3) +  tm_shape(deltasf) + tm_dots(fill="value",size=1) + tm_facets(by="parameter") +
  tm_layout(legend.position=c("right","top"),legend.height = 12)
tmap_save(t,filename=paste0("../Documents/all_deltas.png"),width=8,height=6)

uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index <- as.numeric(df_sites[3,1:12])
sites_name<- names(df_sites)[1:12]
# plot these points on a map
uk_diag <- uk_diag %>% mutate(deltal=NA,deltau=NA)
uk_diag$deltal[sites_index] <- deltal
uk_diag$deltau[sites_index] <- deltau
legend_text_size <- 0.72
limsdelta <- c(1,2.1)
t1 <- tm_shape(uk_diag) + tm_dots("deltal",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=limsdelta),fill.legend = tm_legend(title=TeX("$\\delta_l$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) + tm_title(text="12 conditioning sites") 
t2 <- tm_shape(uk_diag) + tm_dots("deltau",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=limsdelta),fill.legend = tm_legend(title=TeX("$\\delta_u$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) + tm_title(text="12 conditioning sites") 

plot_name <- "all_deltas_12_sites"
tmap_save(tmap_arrange(t1,t2,ncol=2),filename=paste0(folder_name,plot_name,".png"),height=6,width=6)
tmap_save(tmap_arrange(t1,t2,ncol=2),filename=paste0(folder_name,plot_name,".pdf"),height=6,width=6)

# load estimates for Birmingham to Cromer transect
load("data_processed/iterative_delta_estimates_Birmingham_Cromer_diagonal.RData",verbose=TRUE)

deltal <- deltau <-  c()
for (i in 1:12) {
  deltal[i] <- result[[i]]$deltal_ite[1]
  deltau[i] <- result[[i]]$deltau_ite[1]
}

uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index_diagonal <- c(192,193,194,195,196,197,218,219,220,221,242,263) # first is Birmingham and last is Cromer

# plot these points on a map
uk_diag <- uk_diag %>% mutate(deltal=NA,deltau=NA)
uk_diag$deltal[sites_index_diagonal] <- deltal
uk_diag$deltau[sites_index_diagonal] <- deltau
legend_text_size <- 0.72
limsdelta <- c(1,2.1)
t1 <- tm_shape(uk_diag) + tm_dots("deltal",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=limsdelta),fill.legend = tm_legend(title=TeX("$\\delta_l$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) + tm_title(text="Birmingham to Cromer transect") 
t2 <- tm_shape(uk_diag) + tm_dots("deltau",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=limsdelta),fill.legend = tm_legend(title=TeX("$\\delta_u$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 12,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) + tm_title(text="Birmingham to Cromer transect") 

plot_name <- "all_deltas_Birmingham_Cromer"
tmap_save(tmap_arrange(t1,t2,ncol=2),filename=paste0(folder_name,plot_name,".png"),height=6,width=6)
tmap_save(tmap_arrange(t1,t2,ncol=2),filename=paste0(folder_name,plot_name,".pdf"),height=6,width=6)

# add a map of mu, sigmal and sigmau for Birmingham ----------------------------
load("data_processed/N9000_sequential2_AGG_all12sites_keef90.RData",verbose=TRUE) # temporary without keef constraints
est_all_sf <- est_all_sf %>% dplyr::filter(cond_site %in% names(df_sites)) |> arrange(cond_site) 
tmp1 <- est_all_sf %>% dplyr::filter(cond_site %in% "Birmingham") |> arrange(cond_site)
tmp2 <- tmp1 |> dplyr::select(mu_agg,sigl,sigu,deltal,deltau,cond_site) |> 
  mutate("mu1"=result[[1]]$mu_agg_ite,"sigl1"=result[[1]]$sigl_ite,"sigu1"=result[[1]]$sigu_ite)
limsmu <- c(min(tmp2$mu_agg,na.rm = TRUE),max(tmp2$mu_agg,na.rm = TRUE))
limssig <- c(min(tmp2$sigl,tmp2$sigu,na.rm = TRUE),max(tmp2$sigl,tmp2$sigu,na.rm = TRUE))
estsf <- tmp2
title_map <- ""
pmu[[1]] <- tm_shape(estsf) + tm_dots(fill="mu_agg",fill.scale = tm_scale_continuous(limits=limsmu,values="-brewer.rd_bu",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\mu$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=FALSE) + tm_title(text=title_map) 
pmu[[2]] <- tm_shape(estsf) + tm_dots(fill="mu1",fill.scale = tm_scale_continuous(limits=limsmu,values="-brewer.rd_bu",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\mu$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=TRUE) + tm_title(text=title_map) 
psigl[[1]] <- tm_shape(estsf) + tm_dots(fill="sigl",fill.scale = tm_scale_continuous(limits=limssig,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_l$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=FALSE) + tm_title(text=title_map) 
psigl[[2]] <- tm_shape(estsf) + tm_dots(fill="sigl1",fill.scale = tm_scale_continuous(limits=limssig,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_l$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=TRUE) + tm_title(text=title_map) 
psigu[[1]] <- tm_shape(estsf) + tm_dots(fill="sigu",fill.scale = tm_scale_continuous(limits=limssig,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=FALSE) + tm_title(text=title_map) 
psigu[[2]] <- tm_shape(estsf) + tm_dots(fill="sigu1",fill.scale = tm_scale_continuous(limits=limssig,values="viridis",value.na=misscol,label.na = "Conditioning\n site"),size=point_size, fill.legend = tm_legend(title=TeX("$\\sigma_u$"),frame=FALSE)) +  tm_layout(legend.position=c("right","top"),legend.height = 12.5,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=TRUE,frame=FALSE,legend.show=TRUE) + tm_title(text=title_map) 

pall <- tmap_arrange(pmu[[1]],pmu[[2]],
                     psigl[[1]],psigl[[2]],
                     psigu[[1]],psigu[[2]],
                     ncol=6)
plot_name <- paste0("AGG_separate_iterative_delta_Birmingham")
tmap_save(pall,filename=paste0(folder_name,plot_name,".png"),height=6,width=16)
tmap_save(pall,filename=paste0(folder_name,plot_name,".pdf"),height=6,width=16)

# 6.3 plot sigmas against distance obtained in 6.2 -----------------------------
c12_trans <- c(
  "#C11432", "#B92135", "#B02F37", "#A83C3A", "#A0493D", "#98563F", "#8F6442", "#877144", "#7F7E47", "#778B4A", "#6E994C",
  "#66A64F"
)

c3_trans <- c12_trans[c(1,6,12)]

get_cond_site_distance <- function(i, grid = xyUK20_sf,sites=df_sites) {
  cond_site_index <- get_site_index(i)
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index,],grid)%>%
                                        units::set_units(km)))
  return(dist_cond_site)
}
dij <- unlist(lapply(1:ncol(df_sites),FUN=get_cond_site_distance))
est_all_sf <- est_all_sf %>% dplyr::filter(cond_site %in% names(df_sites)) |> arrange(cond_site) %>% mutate("dij"=dij)
tmp1 <- est_all_sf %>% dplyr::filter(cond_site %in% sites_selection) |> arrange(cond_site)

tmp2 <- data.frame("a"=tmp1$a,"cond_site"=tmp1$cond_site,"b"=tmp1$b,"b_keef"=tmp$b_keef,"dij"=tmp1$dij)
point_size <- 0.3
# split by two sets of three
p1 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[1:3])) + geom_point(aes(x=dij,y=a,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\alpha$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[1:3]])
p2 <- ggplot(tmp2|> dplyr::filter(cond_site %in% sites_selection[4:6])) + geom_point(aes(x=dij,y=a,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\alpha$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[4:6]])
margin = theme(plot.margin = unit(c(0.5,1,0.5,0.5), "cm"))
p3 <- grid.arrange(grobs = lapply(list(p1,p2), "+", margin),ncol=2)
p4 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[1:3])) + geom_point(aes(x=dij,y=b,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\beta$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[1:3]]) + ylim(c(0,1))
p5 <- ggplot(tmp2 |> dplyr::filter(cond_site %in% sites_selection[4:6])) + geom_point(aes(x=dij,y=b,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\beta$"),col=c("Conditioning site")) + scale_color_manual(values=c13[1:ncol(df_sites)][names(df_sites) %in% sites_selection[4:6]]) + ylim(c(0,1))
p6 <- grid.arrange(grobs = lapply(list(p4,p5), "+", margin),ncol=2)
plot_name <- paste0("alpha_scatterplot",site_plot_name,"_selected_sites")
ggsave(p3,filename=paste0(folder_name,plot_name,".png"),width=13,height=4)
ggsave(p3,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=4)
plot_name <- paste0("beta_scatterplot",site_plot_name,"_selected_sites")
ggsave(p6,filename=paste0(folder_name,plot_name,".png"),width=13,height=4)
ggsave(p6,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=4)

site_start <- (df_sites %>% dplyr::select(Birmingham))[3,1]
site_end <- (df_sites %>% dplyr::select(Cromer))[3,1]
uk_diag <- xyUK20_sf %>% mutate(siteID=as.numeric(1:nrow(xyUK20_sf)))
sites_index_diagonal <- c(192,193,194,195,196,197,218,219,220,221,242,263) # first is Birmingham and last is Cromer
site_name_diagonal <- c("Birmingham", paste0("diagonal",1:(length(sites_index_diagonal)-2)),"Cromer")
get_sigma_distance <- function(i, grid = xyUK20_sf,site_names=site_name_diagonal,tmp = result, cond_site_index = sites_index_diagonal) {
  sigu <- tmp[[i]]$sigl_ite
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index[i],],grid) %>%
                                        units::set_units(km)))
  sigud <- data.frame(sigu=sigu,dist=dist_cond_site) 
  return(sigud %>% mutate(cond_site = site_name_diagonal[i]))
}
tmp_sigl <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance)) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))

get_sigma_distance <- function(i, grid = xyUK20_sf,site_names=site_name_diagonal,tmp = result, cond_site_index = sites_index_diagonal) {
  sigu <- tmp[[i]]$sigu_ite
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index[i],],grid) %>%
                      units::set_units(km)))
  sigud <- data.frame(sigu=sigu,dist=dist_cond_site) 
  return(sigud %>% mutate(cond_site = site_name_diagonal[i]))
}
tmp_sigu <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance)) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))
# plot sigmau from iterative delta approach for selected sites 
ylim <- c(0,max(tmp_sigl$sigu,tmp_sigu$sigu,na.rm = TRUE))
sites_selection <- c("Birmingham","diagonal5","Cromer")
p1 <- ggplot(tmp_sigl |> dplyr::filter(cond_site %in% sites_selection)) + geom_point(aes(x=dist,y=sigu,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\sigma_l$"),col=c("Conditioning site")) + scale_color_manual(values=c3_trans) + ylim(ylim)
p2 <- ggplot(tmp_sigu |> dplyr::filter(cond_site %in% sites_selection)) + geom_point(aes(x=dist,y=sigu,col=cond_site),size=point_size) + labs(x="Distance from conditioning site [km]",y=TeX("$\\sigma_u$"),col=c("Conditioning site")) + scale_color_manual(values=c3_trans) +ylim(ylim)
p3 <- grid.arrange(grobs = lapply(list(p1,p2), "+", margin),ncol=2)
plot_name <- paste0("separate_sigmas_fixed_deltas_selected_sites")
ggsave(p3,filename=paste0(folder_name,plot_name,".png"),width=13,height=4)
ggsave(p3,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=4)

# plot parametric sigl and sigu estimates
load("data_processed/iterative_sigmau_estimates_Birmingham_Cromer_diagonal.RData")
get_sigma_distance <- function(i, grid = xyUK20_sf,site_names=site_name_diagonal,tmp = result, cond_site_index = sites_index_diagonal) {
  sigu <- tmp[[i]]$sigu_ite_sigu
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index[i],],grid) %>%
                                        units::set_units(km)))
  sigud <- data.frame(sigu=sigu,dist=dist_cond_site) 
  return(sigud %>% mutate(cond_site = site_name_diagonal[i]))
}
tmp_sigu <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance)) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))

load("data_processed/iterative_sigmal_estimates_Birmingham_Cromer_diagonal.RData")
get_sigma_distance <- function(i, grid = xyUK20_sf,site_names=site_name_diagonal,tmp = result, cond_site_index = sites_index_diagonal) {
  sigu <- tmp[[i]]$sigl_ite_sigl
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index[i],],grid) %>%
                                        units::set_units(km)))
  sigud <- data.frame(sigu=sigu,dist=dist_cond_site) 
  return(sigud %>% mutate(cond_site = site_name_diagonal[i]))
}
tmp_sigl <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance)) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))
ylim <- c(0,max(tmp_sigl$sigu,tmp_sigu$sigu,na.rm = TRUE))
p1 <- ggplot(tmp_sigu) + geom_point(aes(y=sigu,x=dist,col=cond_site)) + scale_color_manual(values = c12_trans,) + labs(x="Distance from conditioning site [km]", y=TeX("$\\sigma_u$"),col=c("Conditioning site")) + theme(legend.position=c("inside"),legend.position.inside = c(0.8,0.45)) + ylim(ylim)
plot_name <- "sigmau_distance_all_sites_fixed_delta"
ggsave(p1,filename=paste0(folder_name,plot_name,".png"),width=10,height=6)
ggsave(p1,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6)
p2 <- ggplot(tmp_sigl) + geom_point(aes(y=sigu,x=dist,col=cond_site)) + scale_color_manual(values = c12_trans) + labs(x="Distance from conditioning site [km]", y=TeX("$\\sigma_l$"),col=c("Conditioning site")) + theme(legend.position=c("inside"),legend.position.inside = c(0.8,0.45)) + ylim(ylim)
plot_name <- "sigmal_distance_all_sites_fixed_delta"
ggsave(p2,filename=paste0(folder_name,plot_name,".png"),width=10,height=6)
ggsave(p2,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6)
# save also side by side
p3 <- grid.arrange(p2 + theme(legend.position="none"),p1,ncol=2)
plot_name <- "sigmas_distance_all_sites_fixed_delta"
ggsave(p3,filename=paste0(folder_name,plot_name,".png"),width=13,height=5)
ggsave(p3,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=5)

# plot deltas
load("data_processed/iterative_sigmas_estimates_Birmingham_Cromer_diagonal.RData",verbose=TRUE)
# examine output
phi1u <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( result[[i]][1,34])))
phi2u <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( result[[i]][1,35])))
phi1l <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( result[[i]][1,36])))
phi2l <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( result[[i]][1,37])))
tmp1_63 <- data.frame(phi1l,phi2l,phi1u,phi2u)

uk_diag <- uk_diag %>% mutate(phi1u=NA,phi2u=NA,phi1l=NA,phi2l=NA)
uk_diag$phi1u[sites_index_diagonal] <- phi1u
uk_diag$phi2u[sites_index_diagonal] <- phi2u
uk_diag$phi1l[sites_index_diagonal] <- phi1l
uk_diag$phi2l[sites_index_diagonal] <- phi2l
legend_text_size <- 0.72
lims1 <- c(min(phi1u,phi1l),max(phi1u,phi1l))
lims2 <- c(min(phi1u,phi1l),max(phi2u,phi2l))

t1 <- tm_shape(uk_diag) + tm_dots("phi1l",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=lims1),fill.legend = tm_legend(title=TeX("$\\phi^{(1)}_l$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 20,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) 
t2 <- tm_shape(uk_diag) + tm_dots("phi2l",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=lims2),fill.legend = tm_legend(title=TeX("$\\phi^{(2)}_l$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 20,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) 
t3 <- tm_shape(uk_diag) + tm_dots("phi1u",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=lims1),fill.legend = tm_legend(title=TeX("$\\phi^{(1)}_u$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 20,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE) 
t4 <- tm_shape(uk_diag) + tm_dots("phi2u",size=0.5,fill.scale = tm_scale_continuous(label.na="",values="brewer.blues",limits=lims2),fill.legend = tm_legend(title=TeX("$\\phi^{(2)}_u$"),frame=FALSE) ) +  tm_layout(legend.position=c("right","top"),legend.height = 20,legend.text.size = legend_text_size,legend.title.size=legend_title_size,legend.reverse=FALSE,legend.show=TRUE,frame=FALSE)  

plot_name <- "all_phis_no_phi0_Birmingham_Cromer"
tmap_save(tmap_arrange(t1,t2,t3,t4,ncol=4),filename=paste0(folder_name,plot_name,".png"),height=6,width=12)
tmap_save(tmap_arrange(t1,t2,t3,t4,ncol=4),filename=paste0(folder_name,plot_name,".pdf"),height=6,width=12)

# 6.4 repeat plot for sigu and sigl -------------------------------------------
# load estimates
load("data_processed/Birmingham_Cromer_abmu_iterative.RData",verbose=TRUE)
# examine output
phi1u <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( tmp_phis_deltas[[i]][[12]][1,6])))
phi2u <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( tmp_phis_deltas[[i]][[12]][1,7])))
phi1l <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( tmp_phis_deltas[[i]][[12]][1,8])))
phi2l <- sapply(1:length(sites_index_diagonal),FUN = function (i) as.numeric(st_drop_geometry( tmp_phis_deltas[[i]][[12]][1,9])))
tmp2_64 <- data.frame(phi1l,phi2l,phi1u,phi2u)
tmp2
tmp1
tmp2-tmp1
get_sigma_distance <- function(i, grid = xyUK20_sf,site_names=site_name_diagonal,tmp = tmp_phis_deltas,sig_which="sigu", cond_site_index = sites_index_diagonal) {
  sig <- tmp[[i]][[12]] %>% dplyr::select(contains(sig_which)) %>% pull()
  sig <- append(sig,NA,after=(cond_site_index[i]-1))
  dist_cond_site <- as.numeric(unlist(st_distance(grid[cond_site_index[i],],grid) %>%
                                        units::set_units(km)))
  sigd <- data.frame(sig=sig,dist=dist_cond_site) 
  return(sigd %>% mutate(cond_site = site_name_diagonal[i]))
}
tmp_sigl <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance,sig_which="sigl")) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))
tmp_sigu <- do.call(rbind,lapply(1:length(site_name_diagonal),FUN=get_sigma_distance,sig_which="sigu")) %>% mutate(cond_site=factor(cond_site,levels=site_name_diagonal))
ylim <- c(0,max(c(tmp_sigl$sig,tmp_sigu$sig),na.rm = TRUE))
p1 <- ggplot(tmp_sigu) + geom_point(aes(y=sig,x=dist,col=cond_site)) + scale_color_manual(values = c12_trans,) + labs(x="Distance from conditioning site [km]", y=TeX("$\\sigma_u$"),col=c("Conditioning site")) + theme(legend.position=c("inside"),legend.position.inside = c(0.8,0.45)) + ylim(ylim)
plot_name <- "sigmau_distance_all_sites_fixed_delta_abmu"
ggsave(p1,filename=paste0(folder_name,plot_name,".png"),width=10,height=6)
ggsave(p1,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6)
p2 <- ggplot(tmp_sigl) + geom_point(aes(y=sig,x=dist,col=cond_site)) + scale_color_manual(values = c12_trans) + labs(x="Distance from conditioning site [km]", y=TeX("$\\sigma_l$"),col=c("Conditioning site")) + theme(legend.position=c("inside"),legend.position.inside = c(0.8,0.45)) + ylim(ylim)
plot_name <- "sigmal_distance_all_sites_fixed_delta_abmu"
ggsave(p2,filename=paste0(folder_name,plot_name,".png"),width=10,height=6)
ggsave(p2,filename=paste0(folder_name,plot_name,".pdf"),width=10,height=6)
# save also side by side
p3 <- grid.arrange(p2 + theme(legend.position="none"),p1,ncol=2)
plot_name <- "sigmas_distance_all_sites_fixed_delta_abmu"
ggsave(p3,filename=paste0(folder_name,plot_name,".png"),width=13,height=5)
ggsave(p3,filename=paste0(folder_name,plot_name,".pdf"),width=13,height=5)

# plots for Section 6.4 -------------------------------------------------------
load("data_processed/iterative_phi0l_phi0u_estimates_Birmingham_Cromer_diagonal.RData",verbose = TRUE)
load("data_processed/N9000_sequential2_AGG_diagonal_sites_Birmingham_Cromer90.RData",verbose=TRUE)
est_all <- as.data.frame(est_all_sf)

