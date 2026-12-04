library(shiny)

# Reserve headroom for parsing, reshaping and other processes.
available_bytes <- tryCatch(ps::ps_system_memory()$avail, error = function(e) NA_real_)
upload_mib <- if (length(available_bytes) == 1L && is.finite(available_bytes)) {
  available_mib <- available_bytes / 1024^2
  # Keep the conservative limit under memory pressure. Above 512 MiB,
  # allocate up to one fifth while preserving at least 448 MiB of headroom.
  conservative <- available_mib / 8
  expanded <- min(available_mib / 5, available_mib - 448)
  max(1, floor(max(conservative, expanded)))
} else {
  64
}
options(shiny.maxRequestSize = upload_mib * 1024^2)
upload_hint <- sprintf("当前单文件上传上限为 %d MiB（启动时估算）。", upload_mib)

read_upload <- function(upload, sheet = NULL) {
  extension <- tolower(tools::file_ext(upload$name))
  if (extension %in% c("xls", "xlsx")) {
    req(sheet)
    reader <- if (extension == "xls") readxl::read_xls else readxl::read_xlsx
    data <- as.data.frame(reader(upload$datapath, sheet = sheet,
      col_types = "text", trim_ws = FALSE, .name_repair = "minimal"))
  } else {
    separator <- switch(extension, csv = ",", tsv = "\t",
                        stop("请选择 CSV、TSV、XLS 或 XLSX 文件。"))
    data <- read.csv(upload$datapath, sep = separator, check.names = FALSE,
                     colClasses = "character", fileEncoding = "UTF-8-BOM")
  }
  names(data) <- trimws(names(data))
  if (anyDuplicated(names(data))) {
    stop("去除列名首尾空格后出现重名列。")
  }
  has_value <- function(column) !is.na(column) & nzchar(trimws(column))
  populated <- rep(FALSE, nrow(data))
  for (column in data) {
    populated <- populated | has_value(column)
    if (all(populated)) break
  }
  data[populated, , drop = FALSE]
}

ui <- fluidPage(
  tags$script(HTML(sprintf("
    document.addEventListener('change', function(event) {
      const input = event.target;
      if (input.type !== 'file' || !input.files.length) return;
      const file = input.files[0];
      const limit = %d;
      if (file.size <= limit * 1048576) return;
      event.stopImmediatePropagation();
      input.value = '';
      window.alert(file.name + '（' + file.size.toLocaleString() + ' 字节）超过本次上限 '
        + limit + ' MiB。请选择较小的文件。本次选择未载入。');
    }, true);", upload_mib))),
  titlePanel("蛋白质组数据工作台"),
  sidebarLayout(
    sidebarPanel(
      h3("上传实验数据"),
      helpText(upload_hint),
      radioButtons("quant_format", "定量数据格式",
                   choices = c("宽表＋样本信息表" = "wide", "标准长表" = "long", "样本行宽表" = "rows")),
      conditionalPanel("input.quant_format == 'long' || input.quant_format == 'rows'",
        fileInput("long_file", "蛋白丰度表（CSV / TSV / XLS / XLSX）", accept = c(".csv", ".tsv", ".xls", ".xlsx")),
        uiOutput("long_file_sheet_ui"),
        conditionalPanel("input.quant_format == 'rows'",
          fileInput("template_file", "载入映射模板（sample_row_mapping.csv）", accept = ".csv"),
          textOutput("template_status")),
        uiOutput("long_mapping_ui"), uiOutput("cell_scope_ui")),
      conditionalPanel("input.quant_format == 'wide'",
      fileInput("proteins", "蛋白定量表（定量宽表 CSV / TSV / XLS / XLSX）", accept = c(".csv", ".tsv", ".xls", ".xlsx")),
      uiOutput("proteins_sheet_ui"),
      fileInput("samples", "样本信息表（CSV / TSV / XLS / XLSX）", accept = c(".csv", ".tsv", ".xls", ".xlsx")),
      uiOutput("samples_sheet_ui"),
      uiOutput("sample_mapping_ui"), uiOutput("quant_mapping_ui"))
    ),
    mainPanel(
      
      tabsetPanel(
        tabPanel("样本质控", textOutput("import_summary"), uiOutput("export_actions"), tableOutput("sample_qc")),
        tabPanel("基因丰度", selectizeInput("gene", "搜索基因", choices = NULL),
                 uiOutput("group_ui"),
                 selectInput("input_scale", "上传值的尺度", c("未取 log2" = "raw", "已取 log2" = "logged")),
                 conditionalPanel("input.input_scale == 'raw'",
                   selectInput("plot_scale", "绘图尺度", c("取 log2 绘图" = "log", "按上传值绘图" = "asis"))),
                 textInput("measure", "纵轴指标名称（可选）", value = ""),
                 uiOutput("gene_downloads"), plotOutput("abundance"), tableOutput("values")),
        tabPanel("火山图",
          radioButtons("diff_source", "火山图数据来源",
                       c("从当前丰度表计算" = "calculate", "上传差异结果表" = "upload")),
          conditionalPanel("input.diff_source == 'calculate'",
            uiOutput("pair_ui"),
            selectInput("diff_scale", "丰度表中的数值尺度", c("请选择" = "", "原始强度" = "raw", "已取 log2" = "logged")),
            conditionalPanel("!input.diff_scale",
              helpText("请选择原始强度或已取 log2，平台将按所选尺度计算火山图。")),
            helpText("适用于两组独立样本。每组至少两个有效样本。原始强度仅保留正值后取 log2，已取 log2 的有限值直接使用。每个蛋白做双侧 Welch t 检验，在当前比较内进行 BH 校正。")),
          conditionalPanel("input.diff_source == 'upload'",
          fileInput("diff_file", "差异结果表（CSV / TSV / XLS / XLSX）", accept = c(".csv", ".tsv", ".xls", ".xlsx")),
          helpText("请选择差异结果表。", upload_hint),
          uiOutput("diff_file_sheet_ui"),
          helpText("log2FC 的正值表示 condition_A 相对 condition_B 升高。"),
          uiOutput("mapping_ui"), tableOutput("mapping_preview")),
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
compare_abundance <- function(data, group_a, group_b, scale) {
  validate(need(group_a != group_b, "请选择两个不同的分组。"))
  x <- data[data$condition %in% c(group_a, group_b), , drop = FALSE]
  validate(need(all(c(group_a, group_b) %in% x$condition), "请重新选择当前数据中的分组。"))
  keys <- x[c("protein_id", "sample_id")]
  duplicate <- anyDuplicated(keys)
  if (duplicate > 0L) {
    repeated <- unique(keys[duplicated(keys), , drop = FALSE])
    examples <- head(repeated, 3)
    detail <- paste(examples$sample_id, examples$protein_id, sep = " / ", collapse = "；")
    validate(need(FALSE, sprintf(
      "当前两组有 %d 个重复的样本与蛋白编号组合，例如 %s。请核对左侧 sample_id 和 protein_id 对应的原表列。若为技术重复，请先按样本和蛋白汇总。",
      nrow(repeated), detail)))
  }
  y <- x$intensity
  if (scale == "raw") {
    y[y <= 0 | !is.finite(y)] <- NA_real_
    y <- log2(y)
  }
  indices <- split(seq_len(nrow(x)), x$protein_id, drop = TRUE)
  stats <- vapply(indices, function(i) {
    i <- i[is.finite(y[i])]
    a <- y[i[x$condition[i] == group_a]]
    b <- y[i[x$condition[i] == group_b]]
    if (min(length(a), length(b)) < 2L) return(c(NA_real_, NA_real_, length(a), length(b)))
    p <- tryCatch(t.test(a, b, paired = FALSE)$p.value, error = function(e) NA_real_)
    c(mean(a) - mean(b), p, length(a), length(b))
  }, numeric(4))
  proteins <- names(indices)
  data.frame(condition_A = group_a, condition_B = group_b, protein_id = proteins,
             gene_name = x$gene_name[match(proteins, x$protein_id)],
             n_A = stats[3, ], n_B = stats[4, ], log2FC = stats[1, ], p_value = stats[2, ],
             padj = p.adjust(stats[2, ], method = "BH"), row.names = NULL)
}

volcano_fc_cutoff <- 1
volcano_p_cutoff <- 0.05

volcano_class <- function(fc, p) {
  valid <- is.finite(fc) & is.finite(p) & p > 0 & p <= 1
  status <- rep("未绘制", length(fc))
  status[valid] <- "未达阈值"
  status[valid & p < volcano_p_cutoff & fc >= volcano_fc_cutoff] <- "显著正向"
  status[valid & p < volcano_p_cutoff & fc <= -volcano_fc_cutoff] <- "显著负向"
  status
}

download_name <- function(...) {
  parts <- trimws(as.character(unlist(list(...))))
  parts <- parts[!is.na(parts) & nzchar(parts)]
  paste(substr(gsub('[[:cntrl:]<>:"/\\\\|?*]', "_", parts), 1, 32), collapse = "_")
}

server <- function(input, output, session) {
  source_name <- function(label) {
    upload <- switch(input$quant_format, wide = input$proteins, input$long_file)
    paste0(download_name(tools::file_path_sans_ext(req(upload$name)), label), ".csv")
  }
  contrast_name <- function(label) {
    pairs <- comparisons()
    i <- as.integer(req(input$contrast))
    req(i %in% seq_len(nrow(pairs)))
    download_name(pairs$cell_line[i], pairs$condition_A[i], "对比",
                  pairs$condition_B[i], input$metric, label)
  }
  lapply(c("long_file", "proteins", "samples", "diff_file"), function(id) {
    sheet_id <- paste0(id, "_sheet")
    output[[paste0(sheet_id, "_ui")]] <- renderUI({
      upload <- input[[id]]
      req(upload, tolower(tools::file_ext(upload$name)) %in% c("xls", "xlsx"))
      validate(need(requireNamespace("readxl", quietly = TRUE), "请先安装 readxl 包。"))
      sheets <- tryCatch(readxl::excel_sheets(upload$datapath), error = function(e) NULL)
      validate(need(length(sheets) > 0, "无法读取 Excel 工作表，请检查文件。"))
      selectInput(sheet_id, "Excel 工作表", choices = sheets)
    })
  })
  raw_diff <- reactive({
    req(input$diff_file)
    x <- tryCatch(read_upload(input$diff_file, input$diff_file_sheet),
                  error = function(e) validate(need(FALSE, conditionMessage(e))))
    validate(need(!is.null(x), "无法读取 CSV / TSV / XLS / XLSX，请检查编码和分隔符。"))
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

  output$mapping_preview <- renderTable({ req(input$diff_file); head(mapped_diff(), 5) }, striped = TRUE)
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
  output$pair_ui <- renderUI({
    req(identical(input$diff_source, "calculate"))
    groups <- sort(unique(as.character(long_data()$condition)))
    validate(need(length(groups) >= 2, "当前丰度表至少需要两个分组。"))
    tagList(selectInput("case_group", "比较组 A", choices = groups, selected = character(0)),
            selectInput("ref_group", "对照组 B", choices = groups, selected = groups[2]))
  })

  diff_data <- reactive({
    if (identical(input$diff_source, "calculate")) {
      req(input$case_group, input$ref_group, input$diff_scale)
      result <- compare_abundance(long_data(), input$case_group, input$ref_group, input$diff_scale)
      if (identical(input$quant_format, "long") && nzchar(cell_column())) result$cell_line <- input$cell_scope
      result$method <- "Welch two-sided; BH across tested proteins"
      result$input_scale <- input$diff_scale
      result$status <- ifelse(is.finite(result$p_value), "tested", "not testable")
      return(result)
    }
    req(identical(confirmed(), signature()))
    mapped_diff()
  })

  output$export_diff <- downloadHandler(
    filename = function() paste0(contrast_name("差异结果"), ".csv"),
    content = function(path) {
      result <- diff_data()
      metric <- req(input$metric)
      req(metric %in% c("padj", "p_value"), metric %in% names(result))
      result$volcano_metric <- metric
      result$volcano_p_cutoff <- volcano_p_cutoff
      result$volcano_abs_log2FC_cutoff <- volcano_fc_cutoff
      result$volcano_class <- volcano_class(result$log2FC, result[[metric]])
      write.csv(result, path, row.names = FALSE, fileEncoding = "UTF-8")
    }
  )

  comparisons <- reactive({
    x <- diff_data()
    unique(x[intersect(c("cell_line", "condition_A", "condition_B"), names(x))])
  })

  output$volcano_controls <- renderUI({
    pairs <- comparisons()
    labels <- paste(pairs$condition_A, "vs", pairs$condition_B)
    if ("cell_line" %in% names(pairs)) labels <- paste(pairs$cell_line, labels, sep = " / ")
    tagList(if (identical(input$diff_source, "calculate"))
              downloadButton("export_diff", "下载当前比较的完整结果 CSV"),
            selectInput("contrast", "比较组", setNames(seq_len(nrow(pairs)), labels)),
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
    status <- volcano_class(fc, p)
    valid <- status != "未绘制"
    label <- htmltools::htmlEscape(x$protein_id)
    if ("gene_name" %in% names(x))
      label <- paste(label, htmltools::htmlEscape(x$gene_name), sep = "<br>")
    points <- data.frame(fc, status, y = -log10(ifelse(valid, p, NA_real_)),
                         tip = paste0(label, "<br>log2FC: ", fc, "<br>", metric, ": ", p))
    list(points = points[valid, , drop = FALSE], excluded = sum(!valid))
  })

  output$volcano_count <- renderText({
    if (identical(input$diff_source, "calculate"))
      tryCatch(diff_data(), validation = function(e) req(FALSE))
    v <- volcano_data()
    sprintf("绘制 %d 条：显著正向 %d 条，显著负向 %d 条，未达阈值 %d 条。因数值无效跳过 %d 条。",
            nrow(v$points), sum(v$points$status == "显著正向"),
            sum(v$points$status == "显著负向"), sum(v$points$status == "未达阈值"), v$excluded)
  })

  output$volcano_plot <- plotly::renderPlotly({
    if (identical(input$diff_source, "calculate"))
      tryCatch(diff_data(), validation = function(e) req(FALSE))
    pts <- volcano_data()$points
    validate(need(nrow(pts) > 0L, "该比较没有可绘制的记录。"))
    palette <- c("未达阈值" = "#969ca3", "显著负向" = "#2972ad", "显著正向" = "#c54839")
    plot <- plotly::plot_ly()
    for (label in names(palette)) {
      subset <- pts[pts$status == label, , drop = FALSE]
      if (nrow(subset)) {
        plot <- plotly::add_markers(plot, data = subset, x = ~fc, y = ~y, text = ~tip,
                    name = label, hoverinfo = "text",
                    marker = list(color = palette[[label]], size = 6, opacity = 0.7))
      }
    }
    guide <- list(color = "#59636c", width = 1, dash = "dash")
    shapes <- lapply(c(-volcano_fc_cutoff, volcano_fc_cutoff), function(x)
      list(type = "line", x0 = x, x1 = x, yref = "paper", y0 = 0, y1 = 1, line = guide))
    shapes[[3]] <- list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                        y0 = -log10(volcano_p_cutoff), y1 = -log10(volcano_p_cutoff), line = guide)
    plot <- plotly::layout(plot, shapes = shapes, showlegend = TRUE,
                   xaxis = list(title = if (identical(input$diff_source, "calculate")) paste0("log2FC（正值表示 ", htmltools::htmlEscape(input$case_group), " 更高）") else "log2FC"),
                   yaxis = list(title = paste0("-log10(", input$metric, ")")))
    plotly::config(plot, displayModeBar = TRUE,
      toImageButtonOptions = list(format = "png", filename = contrast_name("火山图"), scale = 2))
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
    validate(need(!is.null(x) && nrow(x) > 0, "请上传包含样本记录的 CSV / TSV / XLS / XLSX。"),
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
    validate(need(!is.null(x) && nrow(x) > 0, "请上传有数据行的定量 CSV / TSV / XLS / XLSX。"),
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
    validate(need(!is.null(x) && nrow(x) > 0, "请上传含数据行的 CSV / TSV / XLS / XLSX 长表。"),
             need(!anyDuplicated(names(x)), "请修正重复列名。"))
    validate(need(all(nzchar(trimws(names(x)))), "请补全空白列名。"))
    x
  })

  long_aliases <- c(volcano_aliases[c("protein_id", "gene_name")],
                    list(sample_id = sample_aliases$label,
                         condition = sample_aliases$condition,
                         replicate = sample_aliases$replicate,
                         intensity = c("intensity", "Abundance", "LFQ intensity", "丰度", "强度")))

  mapping_template <- reactiveVal(NULL)
  template_status <- reactiveVal("")
  output$template_status <- renderText(template_status())
  observeEvent(input$template_file, {
    t <- tryCatch(read.csv(input$template_file$datapath, colClasses = "character",
                          fileEncoding = "UTF-8-BOM"), error = function(e) NULL)
    required <- c("sample", "condition", "marker")
    valid <- identical(names(t), c("role", "column")) && nrow(t) > 0 &&
      !anyNA(t) && all(nzchar(t$column)) && !anyDuplicated(t$column) &&
      all(t$role %in% c(required, "metadata")) && all(required %in% t$role) &&
      sum(t$role == "sample") == 1 && sum(t$role == "condition") == 1
    if (valid) {
      mapping_template(t)
      template_status(paste("已载入字段映射模板", input$template_file$name))
    } else {
      template_status("此文件未应用。请选择左侧“保存字段映射模板”生成的 CSV，表头为 role 和 column。")
    }
  })
  output$save_template <- downloadHandler(
    filename = function() source_name("字段映射"),
    content = function(path) {
      req(sample_rows())
      markers <- input$row_markers
      extra <- input$row_metadata
      t <- data.frame(role = c("sample", "condition", rep("marker", length(markers)),
                               rep("metadata", length(extra))),
                      column = c(input$row_sample, input$row_condition, markers, extra))
      write.csv(t, path, row.names = FALSE, fileEncoding = "UTF-8")
    })
  long_aliases$sample_id <- c(long_aliases$sample_id, "sample_name")
  long_aliases$gene_name <- c(long_aliases$gene_name, "Genes")
  long_aliases$intensity <- c(long_aliases$intensity, "abundance_ppm")
  long_aliases$protein_id <- c(long_aliases$protein_id, "Protein.Group")

  cell_column <- reactive({
    suggest_column(names(raw_long()), c("cell_line", "细胞系"))
  })
  output$cell_scope_ui <- renderUI({
    req(identical(input$quant_format, "long"), nzchar(cell_column()))
    cells <- sort(unique(trimws(raw_long()[[cell_column()]])))
    cells <- cells[!is.na(cells) & nzchar(cells)]
    selectInput("cell_scope", "分析细胞系", cells)
  })

  output$long_mapping_ui <- renderUI({
    cols <- names(raw_long())
    if (identical(input$quant_format, "rows")) {
      choices <- c("请选择" = "", cols)
      template <- mapping_template()
      selected <- function(role, fallback = character()) {
        if (is.null(template)) return(fallback)
        intersect(template$column[template$role == role], cols)
      }
      missing <- setdiff(template$column, cols)
      return(tagList(
        if (length(missing)) helpText(paste("当前表缺少模板列，请重新核对：", paste(missing, collapse = "、"))),
        selectInput("row_sample", "样本编号", choices,
                    selected = selected("sample", suggest_column(cols, c("Sample ID", "样本编号")))),
        selectInput("row_condition", "分组", choices,
                    selected = selected("condition", suggest_column(cols, c("condition", "group", "分组")))),
        uiOutput("row_group_labels_ui"),
        selectizeInput("row_markers", "蛋白测量列（可多选）", cols, selected = selected("marker"), multiple = TRUE),
        selectizeInput("row_metadata", "保留的样本信息（可多选）", cols, selected = selected("metadata"), multiple = TRUE),
        downloadButton("save_template", "保存字段映射模板"),
        uiOutput("row_filter_ui"),
        uiOutput("row_filter_values_ui"),
        uiOutput("footer_hint"),
        numericInput("row_footer", "末尾说明行数（空白行已自动移除）", 0, min = 0, step = 1),
        uiOutput("row_footer_preview")
      ))
    }
    tagList(h4("长表列名映射"),
      lapply(names(long_aliases), function(f) {
        selectInput(paste0("long_col_", f), f, c("请选择" = "", cols),
                    selected = if (f == "protein_id" && "Protein.Group" %in% cols) "Protein.Group" else suggest_column(cols, long_aliases[[f]]), selectize = FALSE)
      }))
  })

  uploaded_long <- reactive({
    raw <- raw_long()
    if (nzchar(cell_column())) {
      cells <- trimws(raw[[cell_column()]])
      req(input$cell_scope, input$cell_scope %in% cells)
      raw <- raw[!is.na(cells) & cells == input$cell_scope, , drop = FALSE]
    }
    mapping <- vapply(names(long_aliases), function(f) {
      col <- input[[paste0("long_col_", f)]]
      if (is.null(col)) "" else col
    }, character(1))
    missing <- names(mapping)[!mapping %in% names(raw)]
    validate(need(!length(missing), paste("请选择对应列：", paste(missing, collapse = ", "))),
             need(!anyDuplicated(unname(mapping)), "每个长表字段应使用不同的列。"))
    x <- setNames(raw[unname(mapping)], names(mapping))
    for (field in setdiff(grep("^meta[.]", names(raw), value = TRUE), mapping)) x[[field]] <- raw[[field]]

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
  footer_candidate <- reactive({
    req(identical(input$quant_format, "rows"))
    x <- raw_long()
    id <- req(input$row_sample)
    group <- req(input$row_condition)
    markers <- req(input$row_markers)
    req(all(c(id, group, markers) %in% names(x)))
    filled <- function(v) !is.na(v) & nzchar(trimws(v))
    measured <- Reduce(`|`, lapply(x[markers], filled))
    note <- filled(x[[id]]) & !filled(x[[group]]) & !measured
    last_sample <- which(!note)
    if (!length(last_sample)) return(0L)
    nrow(x) - max(last_sample)
  })
  output$footer_hint <- renderUI({
    count <- footer_candidate()
    req(count > 0)
    actionButton("use_footer_candidate", sprintf("末尾 %d 行缺少分组和测量值，点此填入并核对", count))
  })
  observeEvent(input$use_footer_candidate, {
    count <- footer_candidate()
    req(count > 0)
    updateNumericInput(session, "row_footer", value = count)
  })
  output$row_footer_preview <- renderUI({
    req(identical(input$quant_format, "rows"))
    count <- input$row_footer
    x <- raw_long()
    req(length(count) == 1L, is.finite(count), count == floor(count),
        count > 0, count < nrow(x))
    excluded <- head(tail(x, count), 5)
    lines <- apply(excluded, 1, function(row) {
      paste(row[!is.na(row) & nzchar(trimws(row))], collapse = " · ")
    })
    tags$details(
      tags$summary(sprintf("查看将排除的 %d 行（预览 %d 行）", count, length(lines))),
      tags$ol(lapply(lines, tags$li))
    )
  })
  sample_rows <- reactive({
    x <- raw_long()
    id <- input$row_sample
    group <- input$row_condition
    markers <- input$row_markers
    req(id, group, markers)
    extra <- input$row_metadata
    fields <- c(id, group, markers, extra)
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
      result <- data.frame(protein_id = marker, gene_name = sub(unit_suffix, "", marker), sample_id = ids,
                 condition = groups, replicate = "未提供", intensity = value)
      for (field in extra) result[[paste0("meta.", field)]] <- x[[field]]
      result
    })
    do.call(rbind, rows)
  })
  output$row_filter_ui <- renderUI({
    fields <- req(input$row_metadata)
    selectInput("filter_field", "按样本信息筛选", choices = c("全部" = "", fields))
  })
  output$row_filter_values_ui <- renderUI({
    field <- req(input$filter_field)
    req(field %in% input$row_metadata)
    values <- sample_rows()[[paste0("meta.", field)]]
    selectizeInput("filter_values", "保留的取值（留空显示全部）",
                   sort(unique(values[!is.na(values)])), multiple = TRUE)
  })
  long_data <- reactive({
    if (identical(input$quant_format, "rows")) {
      x <- sample_rows()
      field <- input$filter_field
      if (length(field) && field %in% input$row_metadata && length(input$filter_values)) {
        x <- x[x[[paste0("meta.", field)]] %in% input$filter_values, , drop = FALSE]
        validate(need(nrow(x) > 0, "当前筛选没有匹配的记录。"))
      }
      return(x)
    }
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

  query_rows <- reactive({
    ids <- groups()
    id <- if (length(ids) == 1L) ids[[1L]] else input$group
    req(length(id) == 1L, id %in% ids)
    x <- long_data()
    x[x$protein_id %in% id, , drop = FALSE]
  })
  values <- reactive(query_rows()[c("sample_id", "condition", "replicate", "intensity")])
  output$gene_downloads <- renderUI({
    req(nrow(query_rows()))
    tagList(downloadButton("gene_csv", "下载查询明细 CSV"),
            downloadButton("gene_png", "下载丰度图 PNG"))
  })
  query_filename <- function(ext) {
    protein <- if (length(groups()) > 1L) req(input$group)
    scope <- if (identical(input$quant_format, "long") && nzchar(cell_column())) input$cell_scope
    label <- if (ext == "csv") "丰度明细" else "丰度图"
    paste0(download_name(input$gene, protein, scope, label), ".", ext)
  }
  output$gene_csv <- downloadHandler(
    filename = function() query_filename("csv"),
    content = function(path) write.csv(query_rows(), path, row.names = FALSE, fileEncoding = "UTF-8"))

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

  draw_abundance <- function() {
    display <- abundance_display()
    stripchart(split(display$y, display$condition), vertical = TRUE, xaxt = "n",
               method = "stack", pch = 19, col = "#237478", main = input$gene,
               xlab = "实验条件", ylab = display$axis)
    axis(1, at = seq_along(levels(display$condition)), labels = levels(display$condition))
    caption <- sprintf("%d 个实验组，共 %d 条观测", nlevels(display$condition),
                       length(display$y) + display$excluded)
    if (display$excluded > 0L)
      caption <- paste0(caption, sprintf("（其中 %d 条未绘制）", display$excluded))
    mtext(caption, side = 3, cex = 0.8)
  }
  output$abundance <- renderPlot(draw_abundance())
  output$gene_png <- downloadHandler(
    filename = function() query_filename("png"),
    content = function(path) {
      png(path, width = 1800, height = 1100, res = 160)
      on.exit(dev.off())
      draw_abundance()
    })
  sample_qc <- reactive({
    qc <- summarise_sample_qc(long_data())
    qc[order(-qc$zero_pct), , drop = FALSE]
  })

  output$export_actions <- renderUI({
    req(nrow(long_data()) > 0)
    tagList(downloadButton("export_long", "下载整理后的长表"),
            downloadButton("export_qc", "下载样本质控表"),
            if (identical(input$quant_format, "rows")) downloadButton("export_audit", "下载清洗记录"))
  })

  output$export_audit <- downloadHandler(
    filename = function() source_name("清洗记录"),
    content = function(path) {
      req(identical(input$quant_format, "rows"))
      x <- long_data()
      full <- sample_rows()
      field <- input$filter_field
      filtering <- length(field) == 1 && field %in% input$row_metadata && length(input$filter_values) > 0
      details <- list(source_file = input$long_file$name,
                      worksheet = if (tolower(tools::file_ext(input$long_file$name)) %in% c("xls", "xlsx")) input$long_file_sheet,
                      sample_column = input$row_sample, group_column = input$row_condition,
                      marker_column = input$row_markers, metadata_column = input$row_metadata,
                      group_labels_used = isTRUE(input$use_group_labels) && !is.null(group_key()),
                      rows_after_blank_removal = nrow(raw_long()), excluded_footer_rows = input$row_footer,
                      records_before_filter = nrow(full), filter_field = if (filtering) field,
                      filter_value = if (filtering) input$filter_values,
                      output_samples = length(unique(x$sample_id)), output_records = nrow(x),
                      missing_intensities = sum(is.na(x$intensity)))
      audit <- data.frame(item = rep(names(details), lengths(details)),
                          value = as.character(unlist(details, use.names = FALSE)))
      write.csv(audit, path, row.names = FALSE, fileEncoding = "UTF-8")
    })

  output$export_long <- downloadHandler(
    filename = function() source_name("丰度长表"),
    content = function(path) write.csv(long_data(), path, row.names = FALSE,
                                       fileEncoding = "UTF-8")
  )
  output$export_qc <- downloadHandler(
    filename = function() source_name("样本质控"),
    content = function(path) write.csv(sample_qc(), path, row.names = FALSE,
                                       fileEncoding = "UTF-8")
  )
  output$import_summary <- renderText({
    x <- long_data()
    sprintf("样本 %d 个 · 分组 %d 个 · 测量记录 %d 条 · 缺失测量值 %d 个",
            length(unique(x$sample_id)), length(unique(x$condition)),
            nrow(x), sum(is.na(x$intensity)))
  })
  output$sample_qc <- renderTable(sample_qc(), digits = 1)
}

shinyApp(ui, server)










