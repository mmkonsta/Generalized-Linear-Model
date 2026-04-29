# Logistic Regression Model I ######################################################################################################
library(dplyr)

#Load the data
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
donner <- read.table("donner-class.txt", row.names = 1,header =TRUE)
head(donner,10)

#Keeping only the variables of interest
donner.na <- donner %>%
              na.omit() %>%
                select(Age,Outcome,Sex)
donner.na$fem = as.numeric(donner.na$Sex=="Female")
head(donner.na)

#Fitting the logistic regression
donlogit <- glm(Outcome ~ Age + fem, data = donner.na, family = binomial(link="logit"))      #logit[P(y=1|Age,fem)]=βο+β1Age+β2fem
summary(donlogit)
#Coefficients:
#            Estimate    Std.Error zvalue  Pr(>|z|)  
#(Intercept)  0.55382    0.41788   1.325   0.1851  
#Age         -0.03561    0.01525  -2.336   0.0195 *
#fem          1.06798    0.48229   2.214   0.0268 *
#
#               βο    se(βο)=sqrt(Ι_11)^-1)     z=βο^/se(βο^)

#MLE (βο^,β1^,β2^)
coef(donlogit)

#Observed Infromation matrix Ι^-1
InfM = round(vcov(donlogit),5)
InfM

#Standard errors: Root squared of the diagonal
sqrt(diag(InfM))

###Ηο:β2=0 vs Η1:β2=!0###
#Likelihood ratio test
donlogit.age = glm(Outcome~Age, data = donner.na, family = binomial(link="logit"))
anova(donlogit.age,test="Chisq")

#Wald test
library("aod")
install.packages("aod")
wald.test(b=coef(donlogit), Sigma=vcov(donlogit), Terms=3)

#Score test
anova(donlogit.age, donlogit, test = "Rao")

### Estimatind odds ratios #####################################################
donlogit$coefficients

#Profile-likelihood CI
confint(donlogit)
#fem          0.14352573  2.048077627

#Wald CI
confint.default(donlogit)
#fem          0.12271145  2.013241937

exp(donlogit$coefficients)
#Intercept)         Age         fem 
#1.7398953      0.9650211   2.9094868 
# e^βο             e^β1         e^β2
exp(confint(donlogit))
#calculate profile-likelihood CI
exp(cbind(OR=donlogit$coefficients, confint(donlogit)))
#Age         0.9650211 0.9348223 0.9930661
#fem         2.9094868 1.1543365 7.7529827

#Predicted probabilities of survival
newdata2 <- data.frame(fem=1, Age=mean(donner.na$Age))
newdata2$greP <- predict(donlogit, newdata = newdata2, type="response")
newdata2

newdata3 <- data.frame(fem=0, Age=mean(donner.na$Age))
newdata3$greP <- predict(donlogit, newdata = newdata3, type="response")
newdata3



# Logistic Regression Model II ######################################################################################################

#Creating the data of animal experiment
dose = seq(0,20,2)
trial = rep(20,11)
sick = c(2,6,9,11,17,14,17,18,18,20,19)
dose.sick = data.frame(sick,trial,dose)
dose.sick$prop = dose.sick$sick/dose.sick$trial

#Linear model
dose.sick.lm <- lm(prop~dose,data = dose.sick)
summary(dose.sick.lm)
dose.sick.anova <- anova(dose.sick.lm)
dose.sick.anova

plot(dose.sick$dose,dose.sick$prop,xlim = c(-0.5,20.5), ylim=c(0,1.05), type = "n",cex=1,xlab = "Dose (mg)", ylab = "Proportion sick animals")
points(dose.sick$dose,dose.sick$prop,pch=19,col="red")
abline(dose.sick.lm,lty = 4, lwd = 3, col = "dark grey")
text(locator(), "Linear", col="dark grey", adj=0)

#The response is prop_i=sick_i/20. 
#0 <prop <1 and we can see this is violated

# In logistic/binomial modeling:Each dose has a different mean proportion.


#Logistic regression model #####################################################
dose.sick.logit <- glm(cbind(sick, trial-sick)~dose, family = binomial(link = "logit"), data = dose.sick)  #Bin needs #suuccess and #failures => #sick and #trial-sick
summary(dose.sick.logit)
#Coefficients:
#             Estimate Std. Error  z value    Pr(>|z|)    
#(Intercept) -1.40353    0.31484   -4.458    8.28e-06 ***
#dose         0.26429    0.03731    7.084    1.40e-12 ***
#
#βο^=-1.40353  =>  the log-odds of sickness when dose is zero => π(0)=1/1+e^1.40353 = 0.197 => 19.7% predicted sick at dose 0
#β1^=0,26429   =>  for each +1 mg dose, the log-odds of sickness increase by 0.264  => OR = e^0.26429=1.30 => Each extra mp multilpies the odds of sickness by about 1.30
#Std.Error 
#z-value = Estimate/Std.Error. For dose z=7.084 and P(>|z|)=0=>reject the Ho:β_j=0

#Null deviance: 88.9834  on 10  degrees of freedom
#Residual deviance:  8.0959  on  9  degrees of freedom
#AIC: 40.768
#Number of Fisher Scoring iterations: 4

#Null model=model with only intercept
#logit(π_ι)=βο   Same probability of sockness fro all doses.
#88.98 this is large so dose matters.

#Residual deviance=lack of fit of the fitted logistic model
#logit(π_ι)=βο+β1*dose
#8.096 huge drop . Adding dose explains most of the structure in the data

#Does the logistic model fits the data adequately?
#Ho:logistic model is correct
#the residual deviance ~ Χ^2 with df=N-p=#groups(dose levels)- #parameters
#So we compare 8.10 vs Χ^2 with df=9
#If model fits well : Residual deviance/df = 1 = 0.90 , very close to 1

#AIC: 40.768 => AIC of model with just intecept - AIC of the model we made
#So for example if we have another one fit with AIC = 35 that model would be better.
#Lower AIC better model

#Fisher Scoring is an algorithm used to estimate the parameters (coefficients) in a logistic regression.
#it took 4 iterations for the algorithm to converge

curve(predict(dose.sick.logit, data.frame(dose=x),type = "resp"),add=TRUE,col="steelblue",lwd=3)
text(locator(), "Logistic", col="steelblue", adj=0)


### Bootstrap and Wald test for LD_50###########################################

#Why use bootstrap for LD_50?
#LD_50 = dose that produce the effect in 50 % of the population
#The dose where π(x)=0.5 => x = -βο/β1 => LD_50 = -βο/β1
#Bootstrap approximates the sampling distribution of LD_50 by repeatedly resampling the data and recaculating the LD_50

library(boot)
LD50S <- function(formula, data, indices)
{
     dt<-data[indices,]
     mod2<-glm(formula, family=binomial("logit"), data=dt)
     return(as.numeric(-mod2$coefficients[1]/mod2$coefficients[2]))
}

set.seed(12345)
boot.sick <- boot(dose.sick,LD50S,R=1000,formula=cbind(sick, trial-sick)~dose)
head(boot.sick$t)             #contains 1000 LD50 estimates from resampled datasets.
boot.ci(boot.sick, index = 1, type = "all", conf =0.95)
#BOOTSTRAP CONFIDENCE INTERVAL CALCULATIONS
#Based on 1000 bootstrap replicates
#Intervals : 
# Level      Normal              Basic         
#  95%   ( 4.019,  6.825 )   ( 4.234,  7.100 )  

#Level     Percentile            BCa          
# 95%   ( 3.522,  6.387 )   ( 3.808,  6.503 )  

#Normal: assumes bootstrap estimates are rougly normal disrtibuted
#Percentile: takes the perc direclty from bootstrap estimates
#BCa: adjusts fro bias and skewness in bootstrap disrtibution
#Bootstrap 95% CI ranges from ≈ 3.35 to 7.20, depending on method
#This means: we are 95% confident that the true LD50 is somewhere in this range

install.packages("msm")
library(msm)
MLE=coef(dose.sick.logit)
Vhat=vcov(dose.sick.logit)
L50hat=-MLE[1]/MLE[2]
L50.se=deltamethod(g~-x1/x2,MLE,Vhat) # xi is the ith element in MLE
L50.se
cat("\n L50% is estimated to be",L50hat,"with 95% Wald CI (",round(L50hat+c(-1,1)*qnorm(0.975)*L50.se,2),") \n")

#using delta method we estimate the variance of LDA_50
#Once we have standard error, we contsruct the Wald CI (SE(LD50)=0.7147698)
#LD50 estimate: 5.311 with 95% Wald CI (3.91, 6.71)
#Point estimates are the same (both use same MLE).
#Wald CI is slightly narrower than bootstrap CI.


### Analysis with other link functions ##########################################
dose.sick.probit <- glm(cbind(sick, trial-sick)~dose, family = binomial(link = "probit"), data = dose.sick)  
dose.sick.cloglog <- glm(cbind(sick, trial-sick)~dose, family = binomial(link = cloglog), data = dose.sick)  
dose.sick.loglogv<- glm(cbind(sick, trial-sick)~dose,family=binomial(link=loglogv), data=dose.sick)
dose.sick.logit
dose.sick.probit
dose.sick.cloglog
dose.sick.loglogv

logloga <- function()                                                           # Creating log-log link function
{
  ## link log(-log(mu))=eta (eta is the linear predictor)
  linkfun <- function(mu) log(-log(mu))
  ## inverse link mu=exp(-exp(eta))
  linkinv <- function(eta) exp(-exp(eta))
  ## derivative of invlink wrt eta
  mu.eta <- function(eta) -exp(-exp(eta))*exp(eta)
  valideta <- function(eta) TRUE
  link <- "logloga"
  structure(list(linkfun = linkfun, linkinv = linkinv,
                 mu.eta = mu.eta, valideta = valideta, name = link),
            class = "link-glm")
}
loglogv <- logloga()
loglogv$linkfun(loglogv$linkinv(27)) ## check invertibility
library("numDeriv")
all.equal(grad(loglogv$linkinv,2),loglogv$mu.eta(2)) ## check derivative


### GOF ########################################################################
#Pearson Chi-Square test for logit
X2.lo <- sum(residuals(dose.sick.logit, type="pearson")^2) # Pearson residuals squared sum
df.lo <- summary(dose.sick.logit)$df.residual # Degrees of freedom
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#Ho:the model fits the data 
#Large p-value(>0.05)->do not reject Ho
#Small p-value(<0.05)->reject Ho

#Deviance test for logit
with(dose.sick.logit, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#Ho:the model fits the data 
#D~X^2 with df = n-p
#Large p-value → fail to reject H0 → model fits well.
#D=2(log-likelihood of saturated model−log-likelihood of fitted model)

#Hosmer-Lemeshow test for logit

#With continuous regressors the #diff classes increase with the sample size
#=>asymptotics for Pearson and deviance statistics dont apply 
#Solution
#Group observations into g strata based on predicted probabilities 
#For example, if 𝑔=10(deciles):
#Group 1 → lowest 10% predicted probabilities
#Group 2 → next 10% …
#Group 10 → highest 10% predicted probabilities
#Compare the X^2 with df=g-2
#Large p-value → model fits well; small p-value → lack of fit.


### Residuals ##################################################################
#Deviance residuals vs linear predictor
donl <- dose.sick.logit
donl.rdev <- residuals(donl, type="deviance")
plot(predict(donl), donl.rdev, xlab="Linear predictor", ylab="Deviance residuals")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(donl.rdev ~ predict(donl))  # Add loess smooth + 95% confidence bands
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(donl))
lines(predict(donl)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(donl)[j], lo.pred$fit[j] + 2*lo.pred$s[j], lty=2, col="red")
lines(predict(donl)[j], lo.pred$fit[j] - 2*lo.pred$s[j], lty=2, col="red")
#The blue line is the trend. Ideally this line should be roughly horizontal and stay close to 0.
#No problem seem to be present


# Logistic Regression Model III #####################################################################################################
### Toy example ###
toy1 <- data.frame( y=c(0,0,0,0,1,1,1,1), x1=c(1,2,3,4,5,6,10,11) , x2=c(3,2,-1,-1,2,4,1,0))
toy1
#Separation happens when a predictor perfectly predicts the outcome
#y=1 if x1 > 3
#y=0 if x1 <= 3
#The classes are perfectly separated.

t1m <- glm(y~x1+x2, data = toy1, family = binomial)
#Warning message:
#glm.fit: fitted probabilities numerically 0 or 1 occurred 
#Why?
#MLE's goal:
#If y = 1 -> predicted probability should be near 1
#If y = 0 -> predicted probability should be near 0
#It is actually possible to getr almost perfect predictions

#Logistic model:
#π(x)=1/[1+e^-(βο+β1x)]
#Case A - moderate slope
#small x   =>    predicted π: 0.2
#large x   =>    predicted π: 0.8
#Case b - larger slope
#small x   =>    predicted π: 0.05
#large x   =>    predicted π: 0.95
#Case A - huge slope
#small x   =>    predicted π: 0.0000001
#large x   =>    predicted π: 0.9999999
#making β1 bigger always improve the likelihood so it tend to infinity
#MLE exists only if: there is a finite β that maximizes likelihood.

summary(t1m)
#Coefficients:
#              Estimate  Std. Error  z value   Pr(>|z|)
#(Intercept)    -75.65  169554.14   0.000        1
#x1              15.31   27674.62   0.001        1
#x2              10.96   65366.63   0.000        1
#Std. Error very extreme


### Endometrial cancer study ###
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
endometrial <- read.table("endometrial.txt",row.names = 1,header =TRUE)
head(endometrial)
modML <- glm(HG ~ NV + PI + EH, family = binomial("probit"), data = endometrial)
theta_mle <- coef(modML)
summary(modML)
#              Estimate Std. Error z value Pr(>|z|)    
#(Intercept)   2.18093    0.85732   2.544 0.010963 *  
# NV            5.80468  402.23641   0.014 0.988486  
#Again extreme Std.Error
as.data.frame(table(HG=endometrial$HG,NV=endometrial$NV))

#Checking for infinite estimates
require(detectseparation)
endometrial_sep <- glm(HG ~ NV + PI + EH, data = endometrial,family = binomial("probit"), method = "detect_separation")
endometrial_sep
#Separation: TRUE 
#Existence of maximum likelihood estimates
#(Intercept)          NV          PI          EH 
#          0         Inf           0           0 
#         0: finite value, Inf: infinity, -Inf: -infinity
#Final estimates
theta_mle+coef(endometrial_sep)


#Key idea ######################################################################
#Instead of maximizing the usual likelihood:Instead of maximizing the usual likelihood
#ℓ(𝛽) Firth maximizes a penalized likelihood:ℓ∗(𝛽)=ℓ(𝛽)+penalty It:
#pulls infinite estimates back to finite values
#removes first-order bias
#guarantees existence of estimates




