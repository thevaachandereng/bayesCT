context("")
test_that("The enrollment is", {
  set.seed(200)
  check <- c(replicate(2, rpois(1, 1.5)), replicate(3, rpois(1, 2)))
  set.seed(200)
  expect_equal(as.numeric(table(enrollment(param = c(1.5, 2), 10, time = 2))), check)
  expect_error(enrollment(param = c(1.2, 2), N_total = 20))
  set.seed(52552)
  expect_equal(sum(enrollment(10, 100) == 0), 10)
  expect_error(enrollment(10, -100))
  expect_warning(enrollment(10, 100, 25))
  expect_error(enrollment(0, 100))
})

context("")
test_that("The enrollment rate changes on the day after the knot", {
  set.seed(300)
  # Days 1 and 2 use the first rate and day 3 the second rate
  subjects <- as.numeric(table(enrollment(param = c(10, 1000), N_total = 500, time = 2)))
  expect_equal(length(subjects), 3)
  expect_lt(max(subjects[1:2]), 50)
  expect_gt(subjects[3], 400)
})
