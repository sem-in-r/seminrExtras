# Loads the functions of the package demo (network, gradient descent, method
# comparison, prediction and bootstrap) without running its two analyses, so
# that the analysis scripts and the demo share one implementation.
# Run the scripts in this folder with this folder as the working directory.
local({
  demo_file <- file.path("..", "..", "demo", "seminr-pls-backprop.R")
  if (!file.exists(demo_file)) demo_file <- system.file("demo", "seminr-pls-backprop.R", package = "seminrExtras")
  code <- readLines(demo_file)
  end <- grep("^# 6\\. ECSI model", code)[1] - 1
  eval(parse(text = code[seq_len(end)]), envir = globalenv())
})
