test_that("model-based Hedges' g uses full-model RMSE and residual df", {
  set.seed(29)
  n_per_group <- 20
  group <- factor(
    rep(c("Control", "Target", "Other"), each = n_per_group),
    levels = c("Control", "Target", "Other")
  )
  age <- seq_len(3 * n_per_group)
  residual_sd <- c(Control = 0.5, Target = 0.7, Other = 4)
  outcome <-
    0.04 * age +
    ifelse(group == "Target", 1.2, ifelse(group == "Other", -0.8, 0)) +
    stats::rnorm(length(group), sd = residual_sd[as.character(group)])

  model <- stats::lm(outcome ~ group + age)
  beta <- unname(stats::coef(model)[["groupTarget"]])
  residuals <- stats::residuals(model)
  residual_df <- stats::df.residual(model)
  full_model_rmse <- sqrt(sum(residuals^2) / residual_df)
  correction <- 1 - 3 / (4 * residual_df - 1)

  result <- roiflow:::.effect_size_two_group_model(
    beta = beta,
    model = model,
    g = group,
    ref = "Control",
    target = "Target",
    type = "hedges_g_pooled",
    ci = FALSE
  )

  expect_equal(result$es, correction * beta / full_model_rmse, tolerance = 1e-12)
  expect_equal(result$es_notes, "full_model_rmse")

  pairwise_residuals <- residuals[group %in% c("Control", "Target")]
  pairwise_group <- droplevels(group[group %in% c("Control", "Target")])
  pairwise_sd <- sqrt(
    sum((pairwise_residuals - ave(pairwise_residuals, pairwise_group))^2) /
      (length(pairwise_residuals) - 2)
  )
  pairwise_correction <- 1 - 3 / (4 * length(pairwise_residuals) - 9)

  expect_false(isTRUE(all.equal(
    result$es,
    pairwise_correction * beta / pairwise_sd,
    tolerance = 1e-6
  )))
})

test_that("model-based Cohen's d uses full-model RMSE", {
  group <- factor(rep(c("Control", "Target"), each = 12))
  age <- seq_along(group)
  outcome <- 0.1 * age + ifelse(group == "Target", 0.8, 0) +
    rep(c(-1.2, -0.5, 0.2, 0.7), length.out = length(group))
  model <- stats::lm(outcome ~ group + age)
  beta <- unname(stats::coef(model)[["groupTarget"]])
  full_model_rmse <- sqrt(
    sum(stats::residuals(model)^2) / stats::df.residual(model)
  )

  result <- roiflow:::.effect_size_two_group_model(
    beta = beta,
    model = model,
    g = group,
    ref = "Control",
    target = "Target",
    type = "cohen_d_pooled",
    ci = FALSE
  )

  expect_equal(result$es, beta / full_model_rmse, tolerance = 1e-12)
  expect_equal(result$es_notes, "full_model_rmse")
})
