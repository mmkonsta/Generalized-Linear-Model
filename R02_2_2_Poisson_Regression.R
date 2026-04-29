# Poisson Regression ################################################################################################################

#Skin cancer example############################################################################################################

#Load the data for the Skin cancer example
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
nonmel <- read.table("nonmel.txt", header = T)
nonmel
#We want to model:number of cancer case depending on city, age group using Poisson regression
#cases      n         city        age.range
#1      1 172675    Minneapolis     15_24           here with have 1 case in 172675
#2     16 123065    Minneapolis     25_34           here with have 16 cases in 123065
#So taking just the counts would not be ideal. Here we will use rates=cases/population
#Insted of modeling log(E(cases)) we model log(E(cases))=log(n) + Xβ
#log(n) is the offset
#Now the model explains differences in cancer rates, not just counts.

#Poisson model including offset(log)############################################
model.sk <- glm(cases~city+age.range+offset(log(n)), family = poisson(link = "log"), data = nonmel)
summary(model.sk)
#Coefficients:
#                    Estimate   Std.Error    z value     Pr(>|z|)    
#   (Intercept)     -10.8537     0.4475       -24.255     < 2e-16 ***
#  cityMinneapolis  -0.8039      0.0522       -15.399     < 2e-16 ***
#  age.range25_34    2.6302      0.4675        5.627      1.84e-08 ***

### The model ###
#The model is log(rate)= βο+β1*cityMinneapolis+β2*age.range25_34+....
#where cityMinneapolis=1 if Minneapolis or 0 if Dallas
#where age.range25_34=1 if age 25-34 or 0 otherwise

### Interpretation ###
#Interpretation of βο (Intercept)
#The intercept corresponds to the reference group.R chooses Dallas as the reference and age.range = 15-24 .So the coefficient shown is only difference between Minneapolis and Dallas.
#So the intercept represents log(expected cancer rate) for Dallas age 15-24
#Because the model uses the log link we exp : e^(-10.8537)
#Interpretation: For people aged 15-24 in Dallas the estimated skin cancer rate is approx. 1.93×10−5 per person
#Since the model uses offset(log(n)) this is already a rate per individual

#Interpretation of β1 (cityMinneapolis)
#Again because the model is log-linear we exp the coefficient
#exp(-0.8039)=0.447.
#The skin cancer rate in Minneapolis is about 0.447 times the rate in Dallas (for the same age group).

#Interpretation of β2(age.range25_34)
#exp(2.6302)=13.87
#People aged 25–34 have about 13.9 times higher skin cancer rate than people aged 15–24, for the same city.

### Dispersion ###
#For Poisson model we assume var(Y)=E(Y), so the dispersion parameter φ=1 

### Deviance  ###
#Null deviance:     2789.6810  on 15  degrees of freedom
#Residual deviance:    8.2585  on  7  degrees of freedom
#The null model is the model with no predictors. Log(rate)= βο
#The value 2789.68 measures how badly the model fit the data (Large deviance -> poor fit)
#The value 8.2585 measures the deviance of the fitted model
#log(E(cases))=β0+β1cityMinneapolis+β2age.range25_34+β3age.range35_44+...+log(n)
#16 obs , 9 parameters estimated
#Deviance dropped from 2789.68 to 8.26
#City and age explain almost all variation in the data
#The model fits very well

### AIC ###
#AIC: 120.5
#AIC is used to compare models.Lower AIC → better model.
#By itself the number 120.5 does not mean much. It only matters when comparing two models


#Diagnostics####################################################################
### GOF tests ###
# Pearson test Hο:model fits the data well vs H1
X2.sk = sum(residuals(model.sk, type = "pearson")^2)
n.sk = dim(nonmel)[1]
p.sk = length(coef(model.sk))
data.frame(X2s = X2.sk,pvalue = 1 - pchisq(X2.sk, n.sk - p.sk))
#       X2s    pvalue
#  1 8.127321 0.3215009
#p > 0.05 we do not reject Ho => The Poisson model fits the data well.

#Deviance tests Hο:model fits the data well vs H1
Dev.sk = summary(model.sk)$deviance
df.sk  = summary(model.sk)$df.residual
data.frame(Dev = Dev.sk,df = df.sk,pvalue = 1 - pchisq(Dev.sk, df.sk))
# Dev  df    pvalue
#1 8.258518  7 0.3103511
# p > 0.05 we do not reject Ho => The Poisson model fits the data well.

### More tests ###
#LR Hο:β_city=0 vs Η1
library(car)
Anova(model.sk, test = "LR", type = 3)
#cases    LR Chisq Df   Pr(>Chisq)    
#city        258.48  1  < 2.2e-16 ***
#age.range  2560.89  7  < 2.2e-16 ***
#test how much the log-likelihood improves when adding the variable
#Full model : cases ~ city + age.range
#reduced model :cases ~ age.range
#Key idea: 2(l_full-l_reduced)~ Χ2
#city p < 0.05 we reject  Ho => cancer rates differ between Dallas and Minneapolis
#age p < 0.05 we reject  Ho => cancer rates differ between ages

#Wald test Hο:β=0 vs Η1
Anova(model.sk, test = "Wald", type = 3)
#The same results as before using now as a statistic W =[β^/SE(β^)]^2

library(aod)
wald.test(b = coef(model.sk),Sigma = vcov(model.sk),Terms = 3:9)
#Terms 3-9 means that this test, tests all the age coefficients
#So the test checks whether age as a group affects cancer rates
#Chi-squared test:
#X2 = 1324.4, df = 7, P(> X2) = 0.0
#The age variable is statistically significant

#Prediction#####################################################################
#Create dataset to predict for
newdat1 <- nonmel[c("city","age.range")]
newdat2 <- newdat1

#Predicted number of cases per person
newdat1$n <- 1
nonmel$pred.cases.per.one <- exp(predict(model.sk, newdat1))

#Predicted number of cases per 1000 persons
newdat2$n <- 1000
nonmel$pred.cases.per.thousand <- exp(predict(model.sk, newdat2))

#Predicted number of cases per actual population
nonmel$pred.cases <-exp(predict(model.sk))

#Results
nonmel

#Publications example###########################################################################################################

#Load the data for Publication example
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
ab <- read.table("phd-pub.txt",header = TRUE)
head(ab,15)
#This  research studied the number of publications produced by Ph.D biochemists (art) as a function of others covariates

#Fit Poisson model
model.ab <- glm(art~fem+mar+kid5+phd+ment, family=poisson, data=ab)
summary(model.ab)
### Problem ###
#Null deviance: 1817.4  on 914  degrees of freedom
#Residual deviance: 1634.4  on 909  degrees of freedom
#We saw in the previous example that the Residual deviance should approx as the df
#Here we have overdispersion

### Diagnostics ###

#Interpreting the residuals in GLM is difficult. WHY?
#In linear regression the residual is: ei=yi-yi^ and the interpretation is easy, because:
#->the response is continuous,
#->errors have constant variance (≈ same spread),
#->residuals are roughly comparable across observations.

#In Poisson regression, the response is a count and the variancee depends on the mean
#Var(Yi|xi)=E(Yi|xi)=μi
#So the raw differences yi-μi^ is not comparable across obs because:
#->if μ^ is small, the natural variability is small
#->If μ^ is large, the natural variability is large
#We will use DHARMa residuals

#DHARMa residuals
#Step 1 : Suppose we fitted the model
#  For one observation the model predicts μi^=3
#  So according to the model : Yi ~ Poisson(3)
#  This means the number of publications should have behave like a Poisson(3)
#Step 2: Simulate new datasets
#  Now we simulate values from the model
#  simulation               value
#    1                       2
#    2                       4
#    3                       3
#    4                       5 
#    5                       1
#  These values came from Poisson(3)
#Step 3: Compare with the observed values
#  Suppose the real observed value is yi=4
#  Now we compare it with the simulated values
#  Simulated values smaller than 4: 1,2,2,....
#  Lets say it is 7 out of 10
#  So the residual become 7/10 => DHARMa_i=0.7
#Step 4: Repeat for all obs
#Step 5: If model correct these residuals are from 0 to 1
install.packages("DHARMa")
library(DHARMa)
sim.model.ab <- simulateResiduals(model.ab)
plot(sim.model.ab)

#Left plot — QQ plot of DHARMa residuals
#x-axis: Expected (Uniform(0,1))
#y-axis: Observed residuals
#Points should follow the diagonal line
#That means the overall distribution of the model is acceptable

#Right plot — Residuals vs predicted values
#x-axis: predicted values (rank transformed)
#y-axis: DHARMa residuals
#What we expect if the model is correct:
#->residuals randomly scattered
#->no clear pattern
#->smooth line approximately horizontal
#No strong relationship between residuals and predicted values.
#no obvious model misspecification
#no strong nonlinearity

#Overdispersion#################################################################
### Sandwich estimator ###
#Instead of changing the model, we correct the standard errors.
library(sandwich)
library(lmtest)
install.packages("sandwich")
coeftest(model.ab, vcov = sandwich)
summary(model.ab)
#we can see std.erros and p-values have changed
#This gives more reliable inference.

### Quasi-Poisson model ###
#Instead of forcing Var(Yi)=μi, we assume Var(Yi)=φ*μi
#where φ>1 is the dispersion parameter
model.abq <- glm(art ~ fem + mar + kid5 + phd + ment,family = quasipoisson,data = ab)
summary(model.abq)
#(Dispersion parameter for quasipoisson family taken to be 1.829006)
#Dispersion parameter = 1.829 => variance in 0.83 larger than Poisson variance

### Negative Binomial ###
#Insted of modifying variance slightly, we change the distribution
#Negative binomial allows Var(Yi)=μi + α*μi^2
#So variance go faster than the mean
library(MASS)
model.ab.nb <- glm.nb(art ~ fem + mar + kid5 + phd + ment,data = ab)
summary(model.ab.nb)
#The negative binomial estimates are very diff than those based on Poisson

#Summary of all above
round(data.frame(
  Po   = coef(model.ab),   #Poisson
  PoSW = coef(model.ab),  #Poisson Sandwich
  QL   = coef(model.abq),   # Quasi
  NB   = coef(model.ab.nb),  #Neg binomial
  se.Po   = summary(model.ab)$coefficients[, 2],
  se.PoSW = coeftest(model.ab, vcov = sandwich)[,2],
  se.QL   = summary(model.abq)$coefficients[, 2],
  se.NB   = summary(model.ab.nb)$coefficients[, 2]
),4)


#Zero-Inflated Poisson models###################################################
#Sometimes count data contain too many zeros
#number of publications                frequency
#     0                                   400
#     1                                   200
#     2                                   150
#     3                                   80
#A standard Poisson model cannot generate so many zeros.
#So we say the data have zero inflation
#Idea:
#The population is assumed to contain two types of observations:
#  Group 1:Structural zeros
#  Some individuals always produce zeros. Researchers who did no research activity
#  Probability: π
#  Group 2:Poisson counts
#  The rest follow a Poisson distribution Y~Poisson(λ)
#  Probability: 1-π
#So the response is generated by a mixture model:
#P(Y=0)=π+(1-π)*e^(-λ)
#P(Y=y)=(1-π)*[(e^(-λ)*λ^y)/y!]
install.packages("pscl")
library(pscl)
zip.model <- zeroinfl(art ~ fem + mar + kid5 + phd + ment | fem + mar,data = ab,dist = "poisson")
summary(zip.model)
#The output contains two sets of coefficients.
#Count model
# Coefficients affecting the Poisson mean.𝜆=𝑒^𝑋𝛽
#Zero model
#Coefficients affecting the probability of structural zero.
#Usually modeled with logistic regression.logit(π)


















































