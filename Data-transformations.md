# Data transformations in microbial analyses

Author: **Cora Hörstmann**

The following are just a few examples of approaches to make statistical analyses in microbial ecology meaningful. 
🦊 

![Data_trans1 k](https://user-images.githubusercontent.com/44617344/116661241-6df5a080-a994-11eb-9380-ef9d48e50447.jpg)


## 1. Microbial sequencing data

### 1.1. Alpha diversity

* _Why?_

different sequencing depths can provide false estimations of true environmental diversity.

Imagine you record the species in the water to assess the diversity in this location, but you would use different time lengths for recording the species you detect. 


![Data_trans2](https://user-images.githubusercontent.com/44617344/116661567-ed836f80-a994-11eb-8997-593cc6e134a8.jpg)

* _How?_

Rarefaction curves, random subsampling. 
![Data_trans3](https://user-images.githubusercontent.com/44617344/116662228-cbd6b800-a995-11eb-9fd1-2c72f5850ab4.jpg)

Calculate Hill numbers for each sample in your data

R: [iNEXT package](http://johnsonhsieh.github.io/iNEXT/)

```
diversity_iNEXT<-function(abundance){
  suppressPackageStartupMessages(require("dplyr"))
  suppressPackageStartupMessages(require("vegan"))
  require(iNEXT)
  print(packageVersion("iNEXT"))
  
iNEXT_diversity = iNEXT(abundance, q=0,datatype = "abundance", conf = 0.95,nboot = 10)
iNEXT_diversity = iNEXT_diversity$AsyEst
iNEXT_diversity_observed = iNEXT_diversity[,c(1:3)]
iNEXT_diversity_observed = spread(iNEXT_diversity_observed, Diversity, Observed)

iNEXT_diversity_observed = iNEXT_diversity_observed%>%
  dplyr::rename(Richness = `Species richness`)%>%
  dplyr::rename(Shannon = `Shannon diversity`)%>%
  dplyr::rename(Simpson = `Simpson diversity`)
iNEXT_diversity_observed$Site <- as.character(iNEXT_diversity_observed$Site)

iNEXT_diversity_observed <- as_tibble(iNEXT_diversity_observed)

return(iNEXT_diversity_observed)

detach("package:iNEXT", unload=TRUE)
detach("package:dplyr", unload=TRUE)
}

```

### 1.2. Beta diversity; taxonomic compositions, dissimilarity analysis

* _Why?_

Microbial sequencing data is compositional, due to technology. 

![Data_trans4](https://user-images.githubusercontent.com/44617344/116662927-b31ad200-a996-11eb-9767-f727b3289a14.jpg)


* _How?_

## **CLR transformation**

x(CLR) = [log(x1/G(x), log(x2/G(x), ... log(xn/G(x)] 
![Data_trans5](https://user-images.githubusercontent.com/44617344/116663354-46ec9e00-a997-11eb-90a1-8e3b7e246834.jpg)

G(x) = \sqrt[n]{ x1 * x2 ... * xn }

**Advantage:** The sample space are real numbers, thus the information about total amount of samples is preserved in the analysis. 

```
clr <- function(ASV_count, count){

  suppressPackageStartupMessages(require(vegan))
  packageVersion("vegan")
  suppressPackageStartupMessages(require(zCompositions))
  packageVersion("zCompositions")
  
d <- as.data.frame(ASV_count)
sum(d == 0) #filter out low abundance ASVs

d.1 <- data.frame(d[which(apply(d, 1, function(x){mean(x)}) > count),], 
                    check.names=F) 
d.czm <- cmultRepl(t(d.1),  label=0, method="CZM") #CZM is a Bayesian toll for count zeros in compositional datasets. Needs to be done when you want to do a log-ratio transformation afterwards because log-transformations cannot deal with 0s.
d.clr <- t(apply(d.czm, 1, function(x){log(x) - mean(log(x))})) #centered log ratio transformation
mi <- t(d.clr)
d.clrdata <- data.matrix(mi)
d.clrdata <- as.matrix(d.clrdata)
abundance.clr <- as.data.frame(d.clrdata)

return(abundance.clr)

detach("package:zCompositions", unload=TRUE)
detach("package:vegan", unload=TRUE)

}

```

## 2). Environmental Metadata

### z-scoring

![Data_trans6](https://user-images.githubusercontent.com/44617344/116664406-b747ef00-a998-11eb-86e8-8487638b96ce.jpg)

moves the sample mean to 0 and the standard deviation to 1

`lapply(meta_mixo.z[z_score], function(x) {y <-scale(x, center = TRUE, scale = TRUE)})`

## Resources:

[Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224) Microbiome Datasets Are Compositional: And This Is Not Optional

[Chao et al. 2014](https://doi.org/10.1890/13-0133.1) Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in species diversity studies

always helpful: https://mb3is.megx.net/gustame