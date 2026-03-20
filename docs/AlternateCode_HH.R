#Project Group 03 ########################################################################################################################################################


### Load the data ##############################################################
IB <- read.table(
  "C:/Users/henry/Downloads/Assignment In 2005, researchers Rac.txt",
  header = TRUE,
  sep = "\t",
  skip = 12
)
IB

# The dependent variable "seen" is binary, so a Bernoulli logistic regression is the appropriate GLM.
# The primary assignment question is whether W, C, and CW jointly help explain P(seen = 1).


### Fit the primary logistic regression ###########################################################################
IB_logit0 <- glm(seen ~ 1, data = IB, family = binomial(link = "logit"))
IB_logit  <- glm(seen ~ W + C + CW, data = IB, family = binomial(link = "logit"))

summary(IB_logit)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)
#(Intercept) -0.755980   1.968679  -0.384    0.701
#W           -0.009506   0.018147  -0.524    0.600
#C            0.007602   0.027876   0.273    0.785
#CW           0.014361   0.044204   0.325    0.745

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 64.946  on 45  degrees of freedom
#AIC: 72.946

#Number of Fisher Scoring iterations: 4

# Primary confirmatory test:
# H0: beta_W = beta_C = beta_CW = 0
#anova(IB_logit0, IB_logit, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ 1
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        48     65.438                     
#2        45     64.946  3  0.49144   0.9208


### Secondary term-by-term tests in the main-effects model ########################################################
# These are valid conditional tests, but they are secondary to the global test above.

### Likelihood ratio tests ###
IB_logit_W  <- glm(seen ~ C + CW, data = IB, family = binomial(link = "logit"))
IB_logit_C  <- glm(seen ~ W + CW, data = IB, family = binomial(link = "logit"))
IB_logit_CW <- glm(seen ~ W + C,  data = IB, family = binomial(link = "logit"))

anova(IB_logit_W,  IB_logit, test = "Chisq")   # W given C and CW

#Analysis of Deviance Table

#Model 1: seen ~ C + CW
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        46     65.227                     
#2        45     64.946  1  0.28066   0.5963

anova(IB_logit_C,  IB_logit, test = "Chisq")   # C given W and CW

#Analysis of Deviance Table

#Model 1: seen ~ W + CW
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        46     65.021                     
#2        45     64.946  1 0.074132   0.7854

anova(IB_logit_CW, IB_logit, test = "Chisq")   # CW given W and C

#Analysis of Deviance Table

#Model 1: seen ~ W + C
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        46     65.052                     
#2        45     64.946  1  0.10606   0.7447

### Wald tests ###
library("aod")

wald.test(b = coef(IB_logit), Sigma = vcov(IB_logit), Terms = 2)   # W
#Wald test:
#  ----------
  
#  Chi-squared test:
#  X2 = 0.27, df = 1, P(> X2) = 0.6
wald.test(b = coef(IB_logit), Sigma = vcov(IB_logit), Terms = 3)   # C
#Wald test:
#  ----------
  
#  Chi-squared test:
#  X2 = 0.074, df = 1, P(> X2) = 0.79
wald.test(b = coef(IB_logit), Sigma = vcov(IB_logit), Terms = 4)   # CW
#Wald test:
#  ----------
  
#  Chi-squared test:
#  X2 = 0.11, df = 1, P(> X2) = 0.75

### Score tests ###
anova(IB_logit_W,  IB_logit, test = "Rao")
#Analysis of Deviance Table

#Model 1: seen ~ C + CW
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance     Rao Pr(>Chi)
#1        46     65.227                             
#2        45     64.946  1  0.28066 0.27675   0.5988
anova(IB_logit_C,  IB_logit, test = "Rao")
#Analysis of Deviance Table

#Model 1: seen ~ W + CW
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance      Rao Pr(>Chi)
#1        46     65.021                              
#2        45     64.946  1 0.074132 0.074518   0.7849
anova(IB_logit_CW, IB_logit, test = "Rao")
#Analysis of Deviance Table

#Model 1: seen ~ W + C
#Model 2: seen ~ W + C + CW
#Resid. Df Resid. Dev Df Deviance     Rao Pr(>Chi)
#1        46     65.052                             
#2        45     64.946  1  0.10606 0.10577    0.745

res_deviance <- residuals(IB_logit, type = "deviance")
res_pearson  <- residuals(IB_logit, type = "pearson")

res_deviance
res_pearson




#Quadratic logistic regression in W, adjusted for C and CW
IB_logit2 <- glm(seen ~ W + I(W^2) + C + CW, data = IB, family = binomial(link = "logit"))
summary(IB_logit2)



#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -1.791e+01  1.038e+01  -1.725   0.0846 .
#W            3.586e-01  2.153e-01   1.665   0.0958 .
#I(W^2)      -1.901e-03  1.115e-03  -1.706   0.0880 .
#C            6.092e-04  2.872e-02   0.021   0.9831  
#CW           2.243e-02  4.630e-02   0.484   0.6280  
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.633  on 44  degrees of freedom
#AIC: 70.633

#Number of Fisher Scoring iterations: 5


anova(IB_logit, IB_logit2, test = "Chisq")     # LR test for added W^2

#Analysis of Deviance Table

#Model 1: seen ~ W + C + CW
#Model 2: seen ~ W + I(W^2) + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#1        45     64.946                       
#2        44     60.633  1   4.3129  0.03782 *
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

wald.test(b = coef(IB_logit2), Sigma = vcov(IB_logit2), Terms = 3)   # Wald test for W^2

#Wald test:
#  ----------
  
#  Chi-squared test:
#  X2 = 2.9, df = 1, P(> X2) = 0.088

anova(IB_logit, IB_logit2, test = "Rao")       # Score test for added W^2

#Analysis of Deviance Table

#Model 1: seen ~ W + C + CW
#Model 2: seen ~ W + I(W^2) + C + CW
#Resid. Df Resid. Dev Df Deviance    Rao Pr(>Chi)  
#1        45     64.946                              
#2        44     60.633  1   4.3129 2.8461  0.09159 .
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


#Reduced logistic model for testing the W block

IB_logit2_Wblock0 <- glm(seen ~ C + CW, data = IB, family = binomial(link = "logit"))
anova(IB_logit2_Wblock0, IB_logit2, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ C + CW
#Model 2: seen ~ W + I(W^2) + C + CW
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        46     65.227                     
#2        44     60.633  2   4.5936   0.1006


#Univariate quadratic logistic regression in W
IB_logit5 <- glm(seen ~ W + I(W^2), data = IB, family = binomial(link = "logit"))
summary(IB_logit5)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -16.939546  10.189857  -1.662   0.0964 .
#W             0.355141   0.213382   1.664   0.0960 .
#I(W^2)       -0.001854   0.001102  -1.682   0.0926 .
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.980  on 46  degrees of freedom
#AIC: 66.98

#Number of Fisher Scoring iterations: 5



anova(IB_logit0, IB_logit5, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ 1
#Model 2: seen ~ W + I(W^2)
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        48     65.438                     
#2        46     60.980  2   4.4574   0.1077



#Second-order logistic regression in C and CW, with linear W

IB_quad_CCW <- glm(
  seen ~ W + C + CW + I(C^2) + I(CW^2) + C:CW,
  data = IB,
  family = binomial(link = "logit")
)
summary(IB_quad_CCW)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept)  3.988498   7.768621   0.513   0.6077  
#W           -0.020301   0.020488  -0.991   0.3218  
#C            0.286388   0.219518   1.305   0.1920  
#CW          -0.611039   0.355711  -1.718   0.0858 .
#I(C^2)      -0.001267   0.002194  -0.578   0.5636  
#I(CW^2)      0.007816   0.005663   1.380   0.1675  
#C:CW        -0.001575   0.005519  -0.285   0.7753  
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.876  on 42  degrees of freedom
#AIC: 74.876

#Number of Fisher Scoring iterations: 4

# Center predictors
IB$Wc  <- as.numeric(scale(IB$W,  center = TRUE, scale = FALSE))
IB$Cc  <- as.numeric(scale(IB$C,  center = TRUE, scale = FALSE))
IB$CWc <- as.numeric(scale(IB$CW, center = TRUE, scale = FALSE))



#Centered main-effects logistic regression
m_main <- glm(seen ~ Wc + Cc + CWc, data = IB, family = binomial(link = "logit"))
summary(m_main)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)
#(Intercept) -0.462286   0.295121  -1.566    0.117
#Wc          -0.009506   0.018147  -0.524    0.600
#Cc           0.007602   0.027876   0.273    0.785
#CWc          0.014361   0.044204   0.325    0.745

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 64.946  on 45  degrees of freedom
#AIC: 72.946

#Number of Fisher Scoring iterations: 4



#Centered quadratic logistic regression in W
m_W2 <- glm(seen ~ Wc + I(Wc^2) + Cc + CWc,
            data = IB, family = binomial(link = "logit"))
summary(m_W2)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept)  0.0418927  0.3901265   0.107    0.914  
#Wc          -0.0209931  0.0253956  -0.827    0.408  
#I(Wc^2)     -0.0019014  0.0011145  -1.706    0.088 .
#Cc           0.0006092  0.0287235   0.021    0.983  
#CWc          0.0224309  0.0462974   0.484    0.628  
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.633  on 44  degrees of freedom
#AIC: 70.633

#Number of Fisher Scoring iterations: 5


anova(m_main, m_W2, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ Wc + Cc + CWc
#Model 2: seen ~ Wc + I(Wc^2) + Cc + CWc
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#1        45     64.946                       
#2        44     60.633  1   4.3129  0.03782 *
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1




#Centered logistic regression with quadratic terms for C and CW only
#No interaction term here.

m_C_CW_quad <- glm(seen ~ Wc + Cc + CWc + I(Cc^2) + I(CWc^2),
                   data = IB, family = binomial(link = "logit"))
summary(m_C_CW_quad)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -0.647633   0.405266  -1.598   0.1100  
#Wc          -0.020732   0.020433  -1.015   0.3103  
#Cc           0.028532   0.034393   0.830   0.4068  
#CWc          0.003183   0.048321   0.066   0.9475  
#I(Cc^2)     -0.001777   0.001406  -1.265   0.2060  
#I(CWc^2)     0.006652   0.003748   1.775   0.0759 .
#---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.955  on 43  degrees of freedom
#AIC: 72.955

#Number of Fisher Scoring iterations: 4


anova(m_main, m_C_CW_quad, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ Wc + Cc + CWc
#Model 2: seen ~ Wc + Cc + CWc + I(Cc^2) + I(CWc^2)
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        45     64.946                     
#2        43     60.955  2   3.9911   0.1359



#Centered logistic regression with a C × CW interaction
#Linear terms plus one interaction.

m_C_CW_int <- glm(seen ~ Wc + Cc + CWc + Cc:CWc,
                  data = IB, family = binomial(link = "logit"))
summary(m_C_CW_int)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)
#(Intercept) -0.5280420  0.3385251  -1.560    0.119
#Wc          -0.0102477  0.0182699  -0.561    0.575
#Cc           0.0077998  0.0280367   0.278    0.781
#CWc          0.0141973  0.0441889   0.321    0.748
#Cc:CWc       0.0008036  0.0019917   0.403    0.687

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 64.783  on 44  degrees of freedom
#AIC: 74.783

#Number of Fisher Scoring iterations: 4


anova(m_main, m_C_CW_int, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ Wc + Cc + CWc
#Model 2: seen ~ Wc + Cc + CWc + Cc:CWc
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        45     64.946                     
#2        44     64.783  1  0.16324   0.6862



#Centered second-order logistic regression in C and CW
#This is the centered analogue of IB_quad_CCW.

m_C_CW_quad_int <- glm(seen ~ Wc + Cc + CWc + I(Cc^2) + I(CWc^2) + Cc:CWc,
                       data = IB, family = binomial(link = "logit"))
summary(m_C_CW_quad_int)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)
#(Intercept) -0.704987   0.454817  -1.550    0.121
#Wc          -0.020301   0.020488  -0.991    0.322
#Cc           0.023603   0.038187   0.618    0.537
#CWc          0.008747   0.052424   0.167    0.867
#I(Cc^2)     -0.001267   0.002194  -0.578    0.564
#I(CWc^2)     0.007816   0.005663   1.380    0.168
#Cc:CWc      -0.001575   0.005519  -0.285    0.775

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 60.876  on 42  degrees of freedom
#AIC: 74.876

#Number of Fisher Scoring iterations: 4


anova(m_main, m_C_CW_quad_int, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ Wc + Cc + CWc
#Model 2: seen ~ Wc + Cc + CWc + I(Cc^2) + I(CWc^2) + Cc:CWc
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)
#1        45     64.946                     
#2        42     60.876  3   4.0706   0.2539

AIC(m_main, m_W2, m_C_CW_quad, m_C_CW_int, m_C_CW_quad_int)

#df      AIC
#m_main           4 72.94642
#m_W2             5 70.63348
#m_C_CW_quad      6 72.95532
#m_C_CW_int       5 74.78319
#m_C_CW_quad_int  7 74.87580



#Centered additive quadratic logistic regression
#All three predictors have linear and quadratic terms, but there are no interaction terms.

m_all_quad <- glm(seen ~ Wc + Cc + CWc + I(Wc^2) + I(Cc^2) + I(CWc^2),
                  data = IB, family = binomial(link = "logit"))
summary(m_all_quad)

#Coefficients:
#  Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -0.213699   0.456734  -0.468   0.6399  
#Wc          -0.046923   0.030512  -1.538   0.1241  
#Cc           0.015328   0.034715   0.442   0.6588  
#CWc          0.024994   0.051440   0.486   0.6270  
#I(Wc^2)     -0.002684   0.001378  -1.948   0.0514 .
#I(Cc^2)     -0.001612   0.001487  -1.084   0.2783  
#I(CWc^2)     0.008974   0.004532   1.980   0.0477 *
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 55.356  on 42  degrees of freedom
#AIC: 69.356

#Number of Fisher Scoring iterations: 6


anova(m_main, m_all_quad, test = "Chisq")

#Analysis of Deviance Table

#Model 1: seen ~ Wc + Cc + CWc
#Model 2: seen ~ Wc + Cc + CWc + I(Wc^2) + I(Cc^2) + I(CWc^2)
#Resid. Df Resid. Dev Df Deviance Pr(>Chi)  
#1        45     64.946                       
#2        42     55.356  3   9.5899  0.02239 *
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

AIC(m_main, m_all_quad)

#df      AIC
#m_main      4 72.94642
#m_all_quad  7 69.35648

