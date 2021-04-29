# Data transformations in microbial analyses

Author: Cora Hörstmann

The following are just a few examples of approaches to make statistical analysis in microbial ecology meaningful. 
🦊 

## 1. Microbial sequencing data

### 1.1. Alpha diversity

* _Why?_

different sequencing depths can provide false estimations of true environmental diversity

* _How?_

Rarefaction curves, random subsampling 
Calculate Hill numbers for each sample in your data

R: [iNEXT package](http://johnsonhsieh.github.io/iNEXT/)


### 1.2. Beta diversity; taxonomic compositions, dissimilarity analysis

* _Why?_

Microbial sequencing data is compositional, due to technology. 

* _How?_

## **CLR transformation**

x(CLR) = [log(x1/G(x), log(x2/G(x), ... log(xn/G(x)]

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

moves the sample mean to 0 and the standard deviation to 1

`lapply(meta_mixo.z[z_score], function(x) {y <-scale(x, center = TRUE, scale = TRUE)})`

## Resources:

[Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224) Microbiome Datasets Are Compositional: And This Is Not Optional

[Chao et al. 2014](https://doi.org/10.1890/13-0133.1) Rarefaction and extrapolation with Hill numbers: a framework for sampling and estimation in species diversity studies

always helpful: https://mb3is.megx.net/gustame