# Read the two study exports once. Only the in-memory column names and two
# spelling variants of the model labels change. The source files stay intact.
study_models <- c(
  "ChatGPT-6.3-Astra", "Claude-Opus-5.5", "Claude-Sonnet-5.5", "Claude-Haiku-5.5",
  "ChatGPT-6.2-Astra", "GLM-5.4", "Kimi-K-3.1-Pro", "ChatGPT-6-Astra",
  "DeepSeek-V4-Pro", "Qwen4-Max"
)
conditions <- c("No instruction", "Chinese instruction", "English instruction")

read_export <- function(path, columns, rows, expected_hash) {
  if (!file.exists(path)) stop("Missing input file: ", path, call. = FALSE)
  actual <- digest::digest(file = path, algo = "sha256")
  if (!identical(actual, expected_hash)) {
    # Some checkouts convert the original CRLF line endings to LF.
    bytes <- readBin(path, "raw", n = file.size(path))
    canonical <- charToRaw(gsub("\r?\n", "\r\n", rawToChar(bytes), perl = TRUE))
    if (!identical(digest::digest(canonical, algo = "sha256", serialize = FALSE), expected_hash))
      stop("Checksum mismatch. Restore the original study export: ", path, call. = FALSE)
    message("Only line endings differ in ", basename(path), ".")
  }
  x <- utils::read.csv(path, check.names = FALSE, colClasses = "character",
                       fileEncoding = "UTF-8", fill = FALSE)
  if (nrow(x) != rows || !identical(names(x), unname(columns)) || anyNA(x) || any(x == ""))
    stop("Unexpected row count, column names or missing values in ", path, call. = FALSE)
  names(x) <- names(columns)
  x$item_id <- as.integer(x$item_id)
  stopifnot(identical(sort(unique(x$item_id)), seq_len(1175L)), !anyNA(x$item_id))
  x
}

read_study <- function(data_dir) {
  hashes <- utils::read.table(file.path(data_dir, "SHA256SUMS"), colClasses = "character")
  stopifnot(identical(hashes$V2, c("master.csv", "rag.csv")))
  main_columns <- c(
    item_id = "Question ID", textbook_answer = "Textbook Answer", model_answer = "Model Answer",
    tumor_category = "tumor_category", knowledge = "knowledge", polarity = "polarity",
    stem_chars = "stem_chars", model_name = "Model Name", model_version = "Exact Model Version",
    answer_match = "B-C Consistency", text_check = "Text Check", content_check = "Content Check",
    format_compliance = "Format Compliance", answer_clarity = "Answer Clarity",
    test_condition = "Test Condition", reasoning = "Reasoning Effort",
    internet = "Internet Access", temperature = "Temperature", test_date = "Test Date"
  )
  x <- read_export(file.path(data_dir, "master.csv"), main_columns, 35250L, hashes$V1[1])
  x$model_version[x$model_version == "GPT-6.2 Astra"] <- "ChatGPT-6.2-Astra"
  x$model_version[x$model_version == "ChatGPT6-Astra"] <- "ChatGPT-6-Astra"
  x$stem_chars <- as.integer(x$stem_chars)
  x$answer_match <- as.integer(x$answer_match)
  stopifnot(setequal(x$model_version, study_models), setequal(x$test_condition, conditions),
            all(table(x$item_id, x$model_version, x$test_condition) == 1L),
            all(x$textbook_answer %in% LETTERS[1:4]), all(x$model_answer %in% LETTERS[1:4]),
            all(x$answer_match == (x$textbook_answer == x$model_answer)))
  items <- unique(x[c("item_id", "textbook_answer", "tumor_category", "knowledge",
                      "polarity", "stem_chars")])
  stopifnot(nrow(items) == 1175L, all(items$stem_chars > 0),
            length(unique(items$tumor_category)) == 14L, length(unique(items$knowledge)) == 6L,
            sum(items$polarity == "positive") == 739L, sum(items$polarity == "negative") == 436L)
  counts <- tapply(x$answer_match, factor(x$test_condition, levels = conditions), sum)
  stopifnot(all(counts == c(9135L, 9420L, 9530L)))
  message("Master: 35,250 responses. Correct out of 11,750 (none, Chinese, English): ",
          paste(counts, collapse = ", "))

  rag_columns <- c(
    item_id = "Question ID", model_version = "Model Name",
    original = "Model Original Answer under English Instruction",
    without = "Without-RAG Model Choice", with = "With-RAG Model Choice",
    textbook_answer = "Textbook Answer",
    with_match = "Consistency between With-RAG Answer and Textbook Answer",
    without_match = "Consistency between Without-RAG Answer and Textbook Answer"
  )
  r <- read_export(file.path(data_dir, "rag.csv"), rag_columns, 3525L, hashes$V1[2])
  rag_models <- study_models[c(5L, 6L, 9L)]
  stopifnot(setequal(r$model_version, rag_models), all(table(r$item_id, r$model_version) == 1L),
            all(as.matrix(r[c("original", "without", "with", "textbook_answer")]) %in% LETTERS[1:4]))
  flag <- function(answer) ifelse(answer == r$textbook_answer, "Consistent", "Inconsistent")
  stopifnot(all(r$with_match == flag(r$with)), all(r$without_match == flag(r$without)))

  # The original English response and the separate no-RAG run are distinct.
  en <- x[x$test_condition == "English instruction" & x$model_version %in% rag_models, ]
  key <- function(d) paste(d$item_id, d$model_version, sep = "/")
  index <- match(key(r), key(en))
  stopifnot(!anyNA(index), all(r$textbook_answer == en$textbook_answer[index]),
            all(r$original == en$model_answer[index]), sum(r$original != r$without) == 23L)
  correct <- vapply(r[c("original", "without", "with")],
                    function(a) sum(a == r$textbook_answer), integer(1))
  stopifnot(all(correct == c(2758L, 2765L, 3272L)))
  message("RAG: 3,525 matched records. Correct (original, without RAG, with RAG): ",
          paste(correct, collapse = ", "))
  list(master = x, rag = r, models = study_models, conditions = conditions, rag_models = rag_models)
}
