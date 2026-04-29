# Generalizzed Linear Models ########################################################################################################

### The Janka hardness data ####################################################
## Load the data
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
hardwoods <- read.table("hardwoods.txt", header = T)
hardwoods



## First glance
plot(hardwoods$Density,hardwoods$Hardness,xlab="Density",ylab="Hardness",pch=19,main="Density versus Hardness")
#Curvature in the main effect is more-or-less clear
#But so is the variance heterogeneity
#Variance increases as the density increases



## Linear regression model
hw.lin <- lm(Hardness~Density+I(Density^2), data=hardwoods)
summary(hw.lin)
#Coefficients:
#             Estimate   Std. Error t value Pr(>|t|)   
#(Intercept)  -118.0074   334.9669  -0.352  0.72686   
#Density         9.4340    14.9356   0.632  0.53197   
#I(Density^2)    0.5091     0.1567   3.248  0.00267 **

hw.lin.1a <- lm(Hardness~Density+I(Density^2)+I(Density^3), data=hardwoods)
round(summary(hw.lin.1a)$coefficients, 2)
#               Estimate Std. Error t value Pr(>|t|)
#(Intercept)   -641.44    1235.65   -0.52     0.61
#Density         46.86      86.30    0.54     0.59
#I(Density^2)    -0.33       1.91   -0.17     0.86
#I(Density^3)     0.01       0.01    0.44     0.66

#Intercept and linear not significant
#Coefficients change wildly in going from the second to the third degree curve

#Centering#
hardwoods$density <- hardwoods$Density - median(hardwoods$Density)
hw.lin <- lm(Hardness~density+I(density ^2), data=hardwoods)
summary(hw.lin)
#Coefficients:
#               Estimate Std. Error t value Pr(>|t|)    
#(Intercept)  1165.8152    36.8526  31.635  < 2e-16 ***
#density        51.9929     2.6333  19.744  < 2e-16 ***
#I(density^2)    0.5091     0.1567   3.248  0.00267 ** 

hw.lin.1a <- lm(Hardness~density+I(density^2)+I(density^3), data=hardwoods)
round(summary(hw.lin.1a)$coefficients, 2)
#             Estimate Std. Error t value Pr(>|t|)
#(Intercept)   1174.02      41.70   28.15     0.00
#density         50.41       4.47   11.27     0.00
#I(density^2)     0.42       0.26    1.58     0.13
#I(density^3)     0.01       0.01    0.44     0.66

#More stable results after centering

#The proponents of removing the intercept and slope terms from the zero centered form argue that regressions through the origin 
#are often quite sensible models and zero density timbers in this context could be expected to have zero hardness,
#although just why the curve should also be flat at the origin is somewhat more problematical

#This is only ever intended to be a local model with limited scope for extrapolation, so arguing what the behavior of the curve
#should be for densities near zero is evidently to argue about what happens at a point well beyond the intended scope of the model



## Breusch-Pagan test
#After fitting the model hw.lin and hw.lin.1a we want to check -> Ho:Var(Y|X)=σ^2 (constant) vs Η1:Var(Y|X) depends on X
library(car)
ncvTest(hw.lin)
#Non-constant Variance Score Test
#Variance formula: ~ fitted.values
#Chisquare = 14.95297, Df = 1, p = 0.00011022
# p << 0.05 => reject the Ho

#studentized Breusch-Pagan test#
library(lmtest)
bptest(hw.lin)
#data:  hw.lin
#BP = 6.6702, df = 2, p-value = 0.03561
# p < 0.05 => reject the Ho


## Box-Cox plot
#After detecting Nonlinearity and Heteroscedasticity we ask : “Can we transform  Y so that linear regression works?”
#Linear Model#
attract.boxcox<-boxcox(lm(Hardness~Density, data=hardwoods),lambda=seq(-0.5,1.5,by=.1))
lambda.attract.max<-max(attract.boxcox$y)
attract.boxcox$x[attract.boxcox$y==lambda.attract.max]
#0.469697

#Quadratic Model#
attract.boxcox<-boxcox(hw.lin, lambda=seq(-0.5,1.5,by=.1))
lambda.attract.max<-max(attract.boxcox$y)
attract.boxcox$x[attract.boxcox$y==lambda.attract.max]
#0.1464646

#It turns out you need something like a square root transformation to make the quadratic regression linear

#But something close to a log transformation to make the variance stable and remove the skewness credibly


#With this clue John Nelder suggested using a generalized linear model
#With a square root link to make the linear predictor linear in density rather than quadratic
#A variance function proportional to the square of the mean

#This implies that the original observations have a gamma distribution with
# μ = (β0 + β1x)2 and Var(y) ∼ μ2



## Gamma met root square link
#Creating link function#
root <- function(){
  linkfun <- function(mu) sqrt(mu)  # g(μ) = √μ
  linkinv <- function(eta) (eta)^2  # μ = η²
  mu.eta <- function(eta) 2*eta     # dμ/dη
  valideta <- function(eta) TRUE   # no restriction
    
  structure(
      list(
      linkfun = linkfun,
      linkinv = linkinv,
      mu.eta = mu.eta,
      valideta = valideta,
      name = "root"
    ),
    class = "link-glm"
  )
}


vroot <- root()
fam <- Gamma(link = "identity")   # initialize

fam$linkfun <- vroot$linkfun
fam$linkinv <- vroot$linkinv
fam$mu.eta <- vroot$mu.eta
fam$valideta <- vroot$valideta
fam$name <- "Gamma with root link"

hw.gamR <- glm(
  Hardness ~ density,
  family = fam,
  data = hardwoods
)
summary(hw.gamR)
#(Dispersion parameter for Gamma family taken to be 0.009716208)

#Null deviance: 11.26788 on 35 degrees of freedom
#Residual deviance: 0.32876 on 34 degrees of freedom 0.32876/0.009716208=33.8362
#The model explains almost all structure in the data


## Plotting the fit
plot(hardwoods$Density,hardwoods$Hardness,xlab="Density",ylab="Hardness",pch=19,main="Density versus Hardness")
hw.gamR.pred <- predict(
  hw.gamR,
  newdata = data.frame(density = hardwoods$density), 
  type = "response",
  se.fit = TRUE
)
lines(hardwoods$Density,hw.gamR.pred$fit,col="red",lwd=3)


