
## 1. Objective

Building on the descriptive analysis in Report 1, this report fits a
multivariable logistic regression model to estimate the association
between several maternal risk factors and low birth weight (LBW),
adjusting for potential confounders simultaneously rather than examining
exposures one at a time.

## 2. Data preparation

```{r load-data}
data(birthwt, package = "MASS")

bw <- birthwt %>%
  mutate(
    smoke = factor(smoke, levels = c(0, 1), labels = c("No", "Yes")),
    race  = factor(race, levels = c(1, 2, 3), labels = c("White", "Black", "Other")),
    ht    = factor(ht, levels = c(0, 1), labels = c("No", "Yes")),
    ui    = factor(ui, levels = c(0, 1), labels = c("No", "Yes")),
    ptl_any = factor(ifelse(ptl > 0, 1, 0), levels = c(0, 1), labels = c("No", "Yes"))
  )
```

Outcome: `low` (1 = birth weight < 2500g). Candidate predictors: maternal
age (`age`), pre-pregnancy weight in pounds (`lwt`), race, smoking status,
history of hypertension, uterine irritability, and any prior preterm
labor.

## 3. Model fitting

```{r model}
model <- glm(
  low ~ age + lwt + race + smoke + ht + ui + ptl_any,
  data = bw,
  family = binomial(link = "logit")
)

summary(model)
```

## 4. Adjusted odds ratios with 95% confidence intervals

```{r ors}
or_table <- tidy(model, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

kable(or_table, caption = "Adjusted odds ratios (multivariable logistic regression)")
```

```{r or-plot, fig.width=7, fig.height=4}
ggplot(or_table, aes(x = reorder(term, estimate), y = estimate)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  coord_flip() +
  scale_y_log10() +
  labs(title = "Adjusted odds ratios for low birth weight",
       x = NULL, y = "Odds Ratio (log scale)") +
  theme_minimal()
```

## 5. Model diagnostics

### 5.1 Overall model fit

```{r fit-stats}
null_model <- glm(low ~ 1, data = bw, family = binomial)
anova(null_model, model, test = "Chisq")

cat("AIC:", round(AIC(model), 1), "\n")
cat("McFadden's pseudo R-squared:",
    round(1 - logLik(model) / logLik(null_model), 3), "\n")
```

### 5.2 Multicollinearity

```{r vif}
car::vif(model)
```

Variance inflation factors well below 5 indicate multicollinearity is
not a concern for this model.

### 5.3 Discrimination: ROC curve and AUC

```{r roc, fig.width=5, fig.height=5}
bw$predicted_prob <- predict(model, type = "response")
roc_obj <- roc(bw$low, bw$predicted_prob)

plot(roc_obj, main = paste0("ROC curve (AUC = ", round(auc(roc_obj), 3), ")"),
     col = "steelblue", lwd = 2)

auc(roc_obj)
ci.auc(roc_obj)
```

## 6. Interpretation

After adjusting for maternal age, pre-pregnancy weight, race, hypertension,
uterine irritability, and prior preterm labor, maternal smoking remains
associated with elevated odds of low birth weight, consistent with the
unadjusted association seen in Report 1. The AUC quantifies the model's
ability to discriminate between mothers who did and did not deliver a
low birth weight infant; values noticeably above 0.5 but below roughly
0.8 suggest modest-to-good discrimination, typical for models built on a
limited set of clinical risk factors rather than a rich feature set. As
with any observational analysis, these associations should be
interpreted as adjusted correlations rather than causal effects, since
residual confounding (e.g., nutrition, socioeconomic status, access to
prenatal care) is not fully captured by the variables available here.

## Session info

```{r session-info}
sessionInfo()
```
