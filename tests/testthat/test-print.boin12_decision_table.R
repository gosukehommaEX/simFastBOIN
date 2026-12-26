test_that("the table prints with the scores and the eliminated outcomes", {
  tab <- boin12_decision_table(target = 0.35, target_resp = 0.25,
                               n = c(0, 3))
  expect_output(print(tab), "desirability score table")
  expect_output(print(tab), "E")
  expect_output(print(tab, desirability = TRUE), "0.295")
  out <- capture.output(res <- print(tab))
  expect_identical(res, tab)
  expect_error(capture.output(print(tab, desirability = NA)), "desirability")
})

test_that("a part of the columns prints as a data frame", {
  tab <- boin12_decision_table(target = 0.35, target_resp = 0.25, n = 3)
  out <- capture.output(print(tab[1:2, c("n_tox", "score")]))
  expect_match(out[1], "^ +n_tox +score$")
  expect_length(out, 3L)
})
