test_that("plan given as a table: columns checked, dates as YYYYMMDD text", {
   p <- canobsR:::.check_plan_table(data.frame(date = as.Date(c("2026-01-12", "2026-01-27")), chunk = c(1, 2)))
   expect_equal(p$date, c("20260112", "20260127"))
   expect_equal(p$chunk, c("1", "2"))
   p <- canobsR:::.check_plan_table(data.frame(date = c("2026-01-12", "20260127"), chunk = "A", other = 1))
   expect_equal(names(p), c("date", "chunk"))
   expect_equal(p$date, c("20260112", "20260127"))
   expect_error(canobsR:::.check_plan_table(data.frame(d = 1, chunk = 1)), "column chunk and a column date")
   expect_error(canobsR:::.check_plan_table(data.frame(date = "20260112")), "column chunk")
})

test_that("align_mosaics() refuses wrong new options before running", {
   d <- tempfile("mosaics_"); dir.create(d)
   ref <- tempfile(fileext = ".tif"); file.create(ref)
   on.exit(unlink(c(d, ref, out), recursive = TRUE))
   out <- tempfile("aligned_")
   expect_error(align_mosaics(d, out, reference = ref, same_geometry = TRUE, plan = data.frame(date = "20260112", chunk = 1)),
                "not both")
   expect_error(align_mosaics(d, out, reference = ref, ref_resolution = "x"), "ref_resolution")
   expect_error(align_mosaics(d, out, reference = ref, ref_resolution = -1), "ref_resolution")
   expect_error(align_mosaics(d, out, reference = ref, same_geometry = NA), "same_geometry")
   expect_error(align_mosaics(d, out, reference = ref, plan = file.path(d, "none.csv")), "plan: file not found")
})
