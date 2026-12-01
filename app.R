library(shiny)

read_upload <- function(upload, sheet = NULL) {
  extension <- tolower(tools::file_ext(upload$name))
  if (extension == "xlsx") {
    req(sheet)
    data <- as.data.frame(readxl::read_xlsx(upload$datapath, sheet = sheet,
      col_types = "text", trim_ws = FALSE, .name_repair = "minimal"))
  } else {
    separator <- switch(extension, csv = ",", tsv = "\t",
                        stop("请选择 CSV、TSV 或 XLSX 文件。"))
    data <- read.csv(upload$datapath, sep = separator, check.names = FALSE,
                     colClasses = "character", fileEncoding = "UTF-8-BOM")
  }
  names(data) <- trimws(names(data))
  if (anyDuplicated(names(data))) {
    stop("去除列名首尾空格后出现重名列。")
  }
  has_value <- function(column) !is.na(column) & nzchar(trimws(column))
  populated <- Reduce(`|`, lapply(data, has_value), init = rep(FALSE, nrow(data)))
  data[populated, , drop = FALSE]
}

ui <- fluidPage(
  titlePanel("蛋白质组数据工作台"),
  sidebarLayout(
    sidebarPanel(
      h3("上传实验数据"),
      radioButtons("quant_format", "定量数据格式",
                   choices = c("宽表＋样本信息表" = "wide", "标准长表" = "long", "样本行宽表" = "rows")),
      conditionalPanel("input.quant_format == 'long' || input.quant_format == 'rows'",
        fileInput("long_file", "蛋白丰度表（CSV / TSV / XLSX）", accept = c(".csv", ".tsv", ".xlsx")),
        uiOutput("long_file_sheet_ui"),
        uiOutput("long_mapping_ui")),
      conditionalPanel("input.quant_format == 'wide'",
      fileInput("proteins", "蛋白定量表（定量宽表 CSV / TSV / XLSX）", accept = c(".csv", ".tsv", ".xlsx")),
      uiOutput("proteins_sheet_ui"),
      fileInput("samples", "样本信息表（CSV / TSV / XLSX）", accept = c(".csv", ".tsv", ".xlsx")),
      uiOutput("samples_sheet_ui"),
      uiOutput("sample_mapping_ui"), uiOutput("quant_mapping_ui"))
    ),
    mainPanel(
      
      tabsetPanel(
        tabPanel("样本质控", uiOutput("export_actions"), tableOutput("sample_qc")),
        tabPanel("基因丰度", selectizeInput("gene", "搜索基因", choices = NULL),
                 uiOutput("group_ui"),
                 selectInput("input_scale", "上传值的尺度", c("未取 log2" = "raw", "已取 log2" = "logged")),
                 conditionalPanel("input.input_scale == 'raw'",
                   selectInput("plot_scale", "绘图尺度", c("取 log2 绘图" = "log", "按上传值绘图" = "asis"))),
                 textInput("measure", "纵轴指标名称（可选）", value = ""),
                 plotOutput("abundance"), tableOutput("values")),
        tabPanel("火山图",
          fileInput("diff_file", "差异结果表（CSV / TSV / XLSX）", accept = c(".csv", ".tsv", ".xlsx")),
          uiOutput("diff_file_sheet_ui"),
          helpText("log2FC 的正值表示 condition_A 相对 condition_B 升高。"),
          uiOutput("mapping_ui"), tableOutput("mapping_preview"),
          uiOutput("volcano_controls"), textOutput("volcano_count"),
          plotly::plotlyOutput("volcano_plot"))

      )
    )
  )
)

volcano_aliases <- list(
  condition_A = c("condition_A", "treatment", "实验组"),
  condition_B = c("condition_B", "control", "对照组"),
  protein_id = c("protein_id", "Protein.IDs", "accession", "蛋白编号"),
  log2FC = c("log2FC", "log2FoldChange", "logFC"),
  p_value = c("p_value", "P.Value", "pval"),
  padj = c("padj", "adj.P.Val", "FDR", "qvalue"),
  gene_name = c("gene_name", "Gene.names", "symbol", "基因名"),
  cell_line = c("cell_line", "细胞系")
)

suggest_column <- function(columns, aliases) {
  normalize <- function(x) tolower(gsub("[ ._-]", "", x))
  hits <- columns[normalize(columns) %in% normalize(aliases)]
  if (length(hits) == 1L) hits else ""
}
server <- function(input, output, session) {
  lapply(c("long_file", "proteins", "samples", "diff_file"), function(id) {
    sheet_id <- paste0(id, "_sheet")
    output[[paste0(sheet_id, "_ui")]] <- renderUI({
      upload <- input[[id]]
      req(upload, tolower(tools::file_ext(upload$name)) == "xlsx")
      validate(need(requireNamespace("readxl", quietly = TRUE), "请先安装 readxl 包。"))
      sheets <- tryCatch(readxl::excel_sheets(upload$datapath), error = function(e) NULL)
      validate(need(length(sheets) > 0, "无法读取 Excel 工作表，请检查文件。"))
      selectInput(sheet_id, "Excel 工作表", choices = sheets)
    })
  })
  raw_diff <- reactive({
    validate(need(input$diff_file, "请上传差异结果表。"))
    x <- tryCatch(read_upload(input$diff_file, input$diff_file_sheet),
                  error = function(e) validate(need(FALSE, conditionMessage(e))))
    validate(need(!is.null(x), "无法读取 CSV / TSV / XLSX，请检查编码和分隔符。"))
    validate(need(nrow(x) > 0L, "文件没有数据行。"),
             need(all(nzchar(trimws(names(x)))) && !anyDuplicated(names(x)),
                  "请修正空白或重复列名。"))
    x
  })

  fields <- names(volcano_aliases)
  output$mapping_ui <- renderUI({
    cols <- names(raw_diff())
    tagList(h4("核对列名"),
            helpText("前四项必选，p_value 和 padj 至少选择一项。多项匹配时请手动选择。"),
            fluidRow(lapply(fields, function(f) column(3,
              selectInput(paste0("map_", f), f, choices = c("请选择" = "", cols),
                          selected = suggest_column(cols, volcano_aliases[[f]]),
                          selectize = FALSE)))),
            actionButton("apply_mapping", "确认映射并绘图"))
  })

  selection <- reactive({
    vapply(fields, function(f) {
      value <- input[[paste0("map_", f)]]
      if (is.null(value)) "" else value
    }, character(1))
  })

  mapped_diff <- reactive({
    x <- raw_diff()
    mapping <- selection()
    required <- c("condition_A", "condition_B", "protein_id", "log2FC")
    missing <- required[mapping[required] == ""]
    validate(need(!length(missing), paste("请选择", paste(missing, collapse = ", "))),
             need(any(nzchar(mapping[c("p_value", "padj")])), "请选择至少一种 P 值。"))
    mapping <- mapping[nzchar(mapping)]
    validate(need(!anyDuplicated(unname(mapping)), "同一列只能用于一个字段。"),
             need(all(mapping %in% names(x)), "请核对新文件的列名。"))
    x <- setNames(x[unname(mapping)], names(mapping))
    for (field in intersect(c("condition_A", "condition_B", "cell_line"), names(x))) {
      x[[field]] <- trimws(x[[field]])
      validate(need(all(!is.na(x[[field]]) & nzchar(x[[field]])),
                    paste(field, "含空值，请补全。")))
    }
    x
  })

  output$mapping_preview <- renderTable(head(mapped_diff(), 5), striped = TRUE)
  confirmed <- reactiveVal(NULL)
  signature <- reactive(list(
    file = input$diff_file$datapath,
    sheet = input$diff_file_sheet,
    columns = selection()
  ))
  observeEvent(input$apply_mapping, {
    req(mapped_diff())
    confirmed(signature())
  }, ignoreInit = TRUE)
  diff_data <- reactive({
    validate(need(identical(confirmed(), signature()), "请核对预览并确认列映射。"))
    mapped_diff()
  })

  comparisons <- reactive({
    x <- diff_data()
    unique(x[intersect(c("cell_line", "condition_A", "condition_B"), names(x))])
  })

  output$volcano_controls <- renderUI({
    pairs <- comparisons()
    labels <- paste(pairs$condition_A, "vs", pairs$condition_B)
    if ("cell_line" %in% names(pairs)) labels <- paste(pairs$cell_line, labels, sep = " / ")
    tagList(selectInput("contrast", "比较组", setNames(seq_len(nrow(pairs)), labels)),
            selectInput("metric", "显著性指标", intersect(c("padj", "p_value"), names(diff_data()))))
  })

  volcano_data <- reactive({
    x <- diff_data()
    pairs <- comparisons()
    i <- as.integer(req(input$contrast))
    metric <- req(input$metric)
    req(i %in% seq_len(nrow(pairs)), metric %in% names(x))
    keep <- rep(TRUE, nrow(x))
    for (field in names(pairs)) keep <- keep & x[[field]] == pairs[[field]][i]
    x <- x[keep, , drop = FALSE]
    fc <- suppressWarnings(as.numeric(x$log2FC))
    p <- suppressWarnings(as.numeric(x[[metric]]))
    valid <- is.finite(fc) & is.finite(p) & p > 0 & p <= 1
    label <- htmltools::htmlEscape(x$protein_id)
    if ("gene_name" %in% names(x))
      label <- paste(label, htmltools::htmlEscape(x$gene_name), sep = "<br>")
    points <- data.frame(fc, y = -log10(ifelse(valid, p, NA_real_)),
                         tip = paste0(label, "<br>log2FC: ", fc, "<br>", metric, ": ", p))
    list(points = points[valid, , drop = FALSE], excluded = sum(!valid))
  })

  output$volcano_count <- renderText({
    v <- volcano_data()
    sprintf("绘制 %d 条，因 log2FC 无效或显著性值不在 (0, 1] 内跳过 %d 条。",
            nrow(v$points), v$excluded)
  })

  output$volcano_plot <- plotly::renderPlotly({
    pts <- volcano_data()$points
    validate(need(nrow(pts) > 0L, "该比较没有可绘制的记录。"))
    plotly::layout(plotly::plot_ly(pts, x = ~fc, y = ~y, text = ~tip,
                   hoverinfo = "text", type = "scatter", mode = "markers",
                   marker = list(color = "#237478", opacity = 0.7)),
                   xaxis = list(title = "log2FC (A / B)"),
                   yaxis = list(title = paste0("-log10(", input$metric, ")")))
  })

  sample_aliases <- list(
    label = c("label", "SampleID", "sample", "样本编号"),
    condition = c("condition", "Group", "实验分组", "分组"),
    replicate = c("replicate", "Rep", "重复编号")
  )

  raw_samples <- reactive({
    req(input$samples)
    x <- tryCatch(read_upload(input$samples, input$samples_sheet),
                  error = function(e) validate(need(FALSE, conditionMessage(e))))
    validate(need(!is.null(x) && nrow(x) > 0, "请上传包含样本记录的 CSV / TSV / XLSX。"),
             need(all(nzchar(trimws(names(x)))) && !anyDuplicated(names(x)),
                  "样本表含空白或重复列名，请修正后上传。"))
    x
  })

  output$sample_mapping_ui <- renderUI({
    cols <- names(raw_samples())
    titles <- c(label = "样本编号", condition = "分组", replicate = "重复编号")
    tagList(h4("样本表列名映射"),
      lapply(names(sample_aliases), function(f) {
        selectInput(paste0("sample_col_", f), titles[[f]],
                    choices = c("请选择" = "", cols),
                    selected = suggest_column(cols, sample_aliases[[f]]),
                    selectize = FALSE)
      }))
  })

  mapped_samples <- reactive({
    x <- raw_samples()
    columns <- vapply(names(sample_aliases), function(f) {
      value <- input[[paste0("sample_col_", f)]]
      if (is.null(value)) "" else value
    }, character(1))
    validate(need(all(columns %in% names(x)), "请为样本编号、分组和重复编号各选一列。"),
             need(!anyDuplicated(unname(columns)), "三个样本字段应使用不同的列。"))
    out <- setNames(x[unname(columns)], names(columns))
    validate(need(all(vapply(out, function(v) all(!is.na(v) & nzchar(trimws(v))),
                             logical(1))), "样本编号、分组或重复编号含空值，请核对。"))
    out
  })
  raw_quant <- reactive({
    req(input$proteins)
    x <- tryCatch(read_upload(input$proteins, input$proteins_sheet),
                  error = function(e) validate(need(FALSE, conditionMessage(e))))
    validate(need(!is.null(x) && nrow(x) > 0, "请上传有数据行的定量 CSV / TSV / XLSX。"),
             need(!anyDuplicated(names(x)), "定量表含重复列名。"))
    x
  })

  output$quant_mapping_ui <- renderUI({
    cols <- names(raw_quant())
    has_lfq <- any(grepl("^LFQ[ .]intensity[ .]", cols))
    tagList(h4("定量表列名映射"),
      selectInput("quant_id", "蛋白编号", c("请选择" = "", cols),
                  selected = suggest_column(cols, volcano_aliases$protein_id),
                  selectize = FALSE),
      selectInput("quant_gene", "基因名", c("请选择" = "", cols),
                  selected = suggest_column(cols, volcano_aliases$gene_name),
                  selectize = FALSE),
      selectInput("quant_mode", "强度列命名", c("MaxQuant LFQ 前缀" = "lfq",
                  "样本编号" = "sample"), selected = if (has_lfq) "lfq" else "sample"),
      tableOutput("quant_matches"))
  })

  quant_matches <- reactive({
    cols <- names(raw_quant())
    labels <- mapped_samples()$label
    mode <- req(input$quant_mode)
    prefix <- "^LFQ[ .]intensity[ .]"
    selected <- if (mode == "lfq") grep(prefix, cols, value = TRUE) else cols[cols %in% labels]
    ids <- if (mode == "lfq") sub(prefix, "", selected) else selected
    missing <- setdiff(labels, ids)
    extra <- setdiff(ids, labels)
    validate(need(!length(missing), paste("未找到强度列：", paste(missing, collapse = ", "))),
             need(!length(extra), paste("样本表缺少编号：", paste(extra, collapse = ", "))),
             need(!anyDuplicated(ids), "强度列重复匹配同一样本。"))
    data.frame(sample_id = ids, source_column = selected)
  })
  output$quant_matches <- renderTable(quant_matches())
  raw_long <- reactive({
    validate(need(input$long_file, "请上传蛋白丰度长表。"))
    x <- tryCatch(read_upload(input$long_file, input$long_file_sheet),
                  error = function(e) validate(need(FALSE, conditionMessage(e))))
    validate(need(!is.null(x) && nrow(x) > 0, "请上传含数据行的 CSV / TSV / XLSX 长表。"),
             need(!anyDuplicated(names(x)), "请修正重复列名。"))
    validate(need(all(nzchar(trimws(names(x)))), "请补全空白列名。"))
    x
  })

  long_aliases <- c(volcano_aliases[c("protein_id", "gene_name")],
                    list(sample_id = sample_aliases$label,
                         condition = sample_aliases$condition,
                         replicate = sample_aliases$replicate,
                         intensity = c("intensity", "Abundance", "LFQ intensity", "丰度", "强度")))

  output$long_mapping_ui <- renderUI({
    cols <- names(raw_long())
    if (identical(input$quant_format, "rows")) {
      choices <- c("请选择" = "", cols)
      return(tagList(
        selectInput("row_sample", "样本编号", choices,
                    selected = suggest_column(cols, c("Sample ID", "样本编号"))),
        selectInput("row_condition", "分组", choices,
                    selected = suggest_column(cols, c("condition", "group", "分组"))),
        uiOutput("row_group_labels_ui"),
        selectizeInput("row_markers", "蛋白测量列（可多选）", cols, multiple = TRUE),
        numericInput("row_footer", "末尾说明行数（空白行已自动移除）", 0, min = 0, step = 1)
      ))
    }
    tagList(h4("长表列名映射"),
      lapply(names(long_aliases), function(f) {
        selectInput(paste0("long_col_", f), f, c("请选择" = "", cols),
                    selected = suggest_column(cols, long_aliases[[f]]), selectize = FALSE)
      }))
  })

  uploaded_long <- reactive({
    raw <- raw_long()
    mapping <- vapply(names(long_aliases), function(f) {
      col <- input[[paste0("long_col_", f)]]
      if (is.null(col)) "" else col
    }, character(1))
    missing <- names(mapping)[!mapping %in% names(raw)]
    validate(need(!length(missing), paste("请选择对应列：", paste(missing, collapse = ", "))),
             need(!anyDuplicated(unname(mapping)), "每个长表字段应使用不同的列。"))
    x <- setNames(raw[unname(mapping)], names(mapping))
    for (f in c("sample_id", "condition", "replicate")) {
      validate(need(all(!is.na(x[[f]]) & nzchar(trimws(x[[f]]))), paste("长表含空值：", f)))
    }
    metadata <- unique(x[c("sample_id", "condition", "replicate")])
    conflicts <- metadata$sample_id[duplicated(metadata$sample_id)]
    validate(need(!length(conflicts), paste("同一样本的分组或重复编号冲突：",
                                            paste(unique(conflicts), collapse = ", "))))
    raw <- trimws(x$intensity)
    x$intensity <- suppressWarnings(as.numeric(raw))
    invalid <- which(!is.na(raw) & raw != "" & !is.finite(x$intensity))
    validate(need(!length(invalid), paste("强度无效，数据行：", paste(head(invalid, 5), collapse = ", "))))
    x
  })

  group_key <- reactive({
    header <- req(input$row_condition)
    if (!grepl("\\([^()]+\\)\\s*$", header)) return(NULL)
    legend <- sub("^.*\\(([^()]*)\\)\\s*$", "\\1", header)
    pairs <- strsplit(strsplit(legend, "[,，]")[[1]], "=", fixed = TRUE)
    if (!all(lengths(pairs) == 2L)) return(NULL)
    codes <- trimws(vapply(pairs, `[[`, character(1), 1))
    labels <- trimws(vapply(pairs, `[[`, character(1), 2))
    if (!all(nzchar(codes) & nzchar(labels)) || anyDuplicated(codes) || anyDuplicated(labels)) return(NULL)
    setNames(labels, codes)
  })
  output$row_group_labels_ui <- renderUI({
    key <- req(group_key())
    checkboxInput("use_group_labels", paste("使用表头分组名称", paste(names(key), key, sep = "=", collapse = "，")), FALSE)
  })
  unit_suffix <- "[[:space:]]+([pnumµμ]?g/[mM]?[lL])$"
  sample_rows <- reactive({
    x <- raw_long()
    id <- input$row_sample
    group <- input$row_condition
    markers <- input$row_markers
    req(id, group, markers)
    fields <- c(id, group, markers)
    validate(need(all(fields %in% names(x)) && !anyDuplicated(fields), "请为编号、分组和蛋白测量选择不同的列。"))
    footer <- req(input$row_footer)
    validate(need(is.finite(footer) && footer >= 0 && footer == floor(footer) && footer < nrow(x),
                  "请填写有效的末尾说明行数。"))
    x <- head(x, nrow(x) - footer)
    ids <- trimws(x[[id]])
    groups <- trimws(x[[group]])
    validate(need(all(!is.na(ids) & nzchar(ids)) && !anyDuplicated(ids), "样本编号须唯一且非空。"),
             need(all(!is.na(groups) & nzchar(groups)), "请补全分组。"))
    key <- group_key()
    if (isTRUE(input$use_group_labels) && !is.null(key)) {
      validate(need(all(groups %in% names(key)), "部分分组编码在表头中没有对应名称，请核对或取消勾选。"))
      groups <- unname(key[groups])
    }
    rows <- lapply(markers, function(marker) {
      raw <- trimws(x[[marker]])
      value <- suppressWarnings(as.numeric(raw))
      validate(need(all(is.na(raw) | raw == "" | is.finite(value)), paste("测量列含非数值：", marker)))
      data.frame(protein_id = marker, gene_name = sub(unit_suffix, "", marker), sample_id = ids,
                 condition = groups, replicate = "未提供", intensity = value)
    })
    do.call(rbind, rows)
  })
  long_data <- reactive({
    if (identical(input$quant_format, "rows")) return(sample_rows())
    if (identical(input$quant_format, "long")) return(uploaded_long())
    validate(need(input$proteins, "请上传蛋白定量表。"))
    validate(need(input$samples, "请上传样本信息表。"))
    
    samples <- mapped_samples()
    tryCatch({
      x <- raw_quant()
      mapping <- quant_matches()
      annotations <- c(input$quant_id, input$quant_gene)
      validate(need(length(annotations) == 2L && all(annotations %in% names(x)) &&
                    !anyDuplicated(annotations) && !any(annotations %in% mapping$source_column),
                    "请选择独立的蛋白编号列和基因名列。"))
      proteins <- setNames(x[annotations], c("Protein.IDs", "Gene.names"))
      for (i in seq_len(nrow(mapping))) {
        col <- mapping$source_column[i]
        raw <- trimws(x[[col]])
        value <- suppressWarnings(as.numeric(raw))
        validate(need(all(is.na(raw) | raw == "" | is.finite(value)),
                      paste("强度列含无效数值：", col)))
        proteins[[paste0("LFQ.intensity.", mapping$sample_id[i])]] <- value
      }
      reshape_maxquant(proteins, samples)
    }, error = function(e) {
      validate(need(FALSE, paste("请检查上传文件：", conditionMessage(e))))
    })
  })
  
  gene_index <- reactive({
    pairs <- unique(long_data()[c("gene_name", "protein_id")])
    pairs <- pairs[complete.cases(pairs), , drop = FALSE]
    tokens <- strsplit(as.character(pairs$gene_name), ";", fixed = TRUE)
    index <- data.frame(gene = trimws(as.character(unlist(tokens))),
                        group = rep(pairs$protein_id, lengths(tokens)))
    unique(index[nzchar(index$gene), , drop = FALSE])
  })

  observe({
    genes <- sort(unique(gene_index()$gene))
    updateSelectizeInput(session, "gene", choices = genes,
                         selected = character(0), server = TRUE)
  })

  groups <- reactive({
    req(input$gene)
    index <- gene_index()
    index$group[index$gene == input$gene]
  })

  output$group_ui <- renderUI({
    if (length(groups()) > 1L)
      selectInput("group", "选择蛋白组", choices = groups())
  })

  values <- reactive({
    ids <- groups()
    id <- if (length(ids) == 1L) ids[[1L]] else input$group
    req(length(id) == 1L, id %in% ids)
    x <- long_data()
    x[x$protein_id %in% id, c("sample_id", "condition", "replicate", "intensity")]
  })

  output$values <- renderTable({
    x <- values()
    x$intensity <- format(x$intensity, scientific = FALSE, digits = 15,
                          big.mark = ",", trim = TRUE)
    x
  }, na = "NA")
  abundance_display <- reactive({
    x <- values()
    logged <- identical(input$input_scale, "logged")
    transform <- !logged && !identical(input$plot_scale, "asis")
    keep <- is.finite(x$intensity)
    if (transform) keep <- keep & x$intensity > 0
    validate(need(any(keep), "当前尺度下没有可绘制的数值。"))
    y <- x$intensity[keep]
    if (transform) y <- log2(y)
    label <- trimws(input$measure)
    if (!length(label) || !nzchar(label)) {
      lfq <- identical(input$quant_format, "wide") && identical(input$quant_mode, "lfq")
      label <- if (lfq) "LFQ intensity" else "蛋白表达值"
      marker <- groups()
      if (length(marker) > 1L) marker <- input$group
      if (length(marker) == 1L && grepl(unit_suffix, marker)) {
        unit <- sub(paste0("^.*?", unit_suffix), "\\1", marker, perl = TRUE)
        label <- paste0("蛋白浓度（", unit, "）")
      }
    }
    list(y = y, condition = factor(x$condition[keep], levels = unique(x$condition)),
         axis = if (logged || transform) paste0("log2(", label, ")") else label,
         excluded = sum(!keep))
  })

  output$abundance <- renderPlot({
    display <- abundance_display()
    stripchart(split(display$y, display$condition), vertical = TRUE, xaxt = "n",
               method = "stack", pch = 19, col = "#237478", main = input$gene,
               xlab = "实验条件", ylab = display$axis)
    axis(1, at = seq_along(levels(display$condition)), labels = levels(display$condition))
    mtext(sprintf("绘制 %d 条，跳过 %d 条；下表显示上传值。",
                  length(display$y), display$excluded), side = 3, cex = 0.8)
  })
  sample_qc <- reactive({
    qc <- summarise_sample_qc(long_data())
    qc[order(-qc$zero_pct), , drop = FALSE]
  })

  output$export_actions <- renderUI({
    req(nrow(long_data()) > 0)
    tagList(downloadButton("export_long", "下载整理后的长表"),
            downloadButton("export_qc", "下载样本质控表"))
  })

  output$export_long <- downloadHandler(
    filename = function() "protein_abundance_long.csv",
    content = function(path) write.csv(long_data(), path, row.names = FALSE,
                                       fileEncoding = "UTF-8")
  )
  output$export_qc <- downloadHandler(
    filename = function() "sample_qc.csv",
    content = function(path) write.csv(sample_qc(), path, row.names = FALSE,
                                       fileEncoding = "UTF-8")
  )
  output$sample_qc <- renderTable(sample_qc(), digits = 1)
}

shinyApp(ui, server)










