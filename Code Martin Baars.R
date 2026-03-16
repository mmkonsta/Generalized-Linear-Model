#Project Group 03 ########################################################################################################################################################
library(aod)
library(glmtoolbox)

### Load the data ##############################################################
setwd("/Users/martin/Documents/GLM/Project")

IB <- read.table("Assignment In 2005, researchers Rac kopie.txt",header = TRUE)
IB

# Data exploration --------------------------------------------------------

# Main boxplots
par(mfrow = c(1, 3))
boxplot(IB$W, main = "C")
boxplot(IB$C, main = "W")
boxplot(IB$CW, main = "CW")
par(mfrow = c(1, 1))
# There seems to be one outlying datapoint for C

# By "seen" group
par(mfrow = c(1, 3))
boxplot(W ~ seen, data = IB, main = "W", names = c("Not seen", "Seen"), ylim = c(50, 160), ylab = "W")
boxplot(C ~ seen, data = IB, main = "C", names = c("Not seen", "Seen"), ylim = c(40, 130), ylab = "C")
boxplot(CW ~ seen, data = IB, main = "CW", names = c("Not seen", "Seen"), ylim = c(20, 80), ylab = "CW")
par(mfrow = c(1, 1))
# When grouping the data, that previous point is no longer outlying, but now we have a new outlyer for C

par(mfrow = c(1, 3))
plot(x = IB$seen, y = IB$W, main = "C")
plot(x = IB$seen, y = IB$C, main = "W")
plot(x = IB$seen, y = IB$CW, main = "CW")
par(mfrow = c(1, 1))
# Inspecting the raw data points. I'm not sure whether I see anything noteworthy here

# Plotting the distributions
par(mfrow = c(1, 2))
hist(IB[IB$seen==0,]$W, xlim = c(40,160), breaks = 10)
hist(IB[IB$seen==1,]$W, xlim = c(40,160), breaks  =5)
par(mfrow = c(1, 2))

par(mfrow = c(1, 2))
hist(IB[IB$seen==0,]$C, xlim = c(40,120), breaks = 10)
hist(IB[IB$seen==1,]$C, xlim = c(40,120), breaks  =10)
par(mfrow = c(1, 2))

par(mfrow = c(1, 2))
hist(IB[IB$seen==0,]$CW, xlim = c(20,70), breaks = 10)
hist(IB[IB$seen==1,]$CW, xlim = c(20,70), breaks  =10)
par(mfrow = c(1, 2))
# Indeed, W is the only variable that's differently distributed between the "seen groups". 
# Therefore I'd say this the variable worth focussing on in the model building

# As an FYI, I reran the analyses below without points 12 & 47 and that didn't influence the results

# Model building ----------------------------------------------------------
# Center
IB$Wc  <- IB$W  - mean(IB$W)
IB$Cc  <- IB$C  - mean(IB$C)
IB$CWc <- IB$CW - mean(IB$CW)

# Models
m0 <- glm(seen~1, data= IB ,family = binomial(link="logit"))
mW <- glm(seen~W, data= IB ,family = binomial(link="logit"))
mWq <- glm(seen~W+I(W^2), data= IB ,family = binomial(link="logit"))
mWc <- glm(seen~Wc, data= IB ,family = binomial(link="logit"))
mWcq <- glm(seen~Wc+I(Wc^2), data= IB ,family = binomial(link="logit"))
mWcqWCcq <- glm(seen~Wc+CWc+I(Wc^2)+I(CWc^2), data= IB ,family = binomial(link="logit"))

summary(m0)
summary(mW)
summary(mWq)
summary(mWc)
summary(mWcq) # Funnily enough the main effect is no longer marg. Quite a change! Does anyone know why? Non-essential multicolinearity?
summary(mWcqWCcq) # Slightly outperforms the model above

# I tried some things in between and ended with this model I just called NEW
NEW <- glm(seen~Wc+CWc+I(Wc^2)*I(CWc^2), data= IB ,family = binomial(link="logit"))
summary(NEW)

# Model comparison
anova(mcW, mcWq, test="Chisq") # Linear vs. quadratic. Quadratic does better
anova(mWcq, mWcqWCcq, test="Chisq") # Quadratic vs. quadratic C and CW
anova(mWcqWCcq, NEW, test="Chisq") # Quadratic C and CW vs. Quadratic interaction

anova(m0, mWcqWCcq, test="Chisq") 
anova(m0, NEW, test="Chisq") # Better than the null!

# full <- glm(seen~Wc+Cc+CWc+I(Wc^2)+I(Cc^2)+I(CWc^2), data= IB ,family = binomial(link="logit"))
# summary(full)

# Bootstrap --------------------------------------------------------------------

# Important: Maybe we can consider bootstrapping since the sample is very small