library(shiny)

ui <- fluidPage(
  titlePanel("蛋白质组数据工作台"),
  sidebarLayout(
    sidebarPanel(
      h3("上传实验数据"),
      fileInput("proteins", "蛋白定量表（MaxQuant CSV）", accept = ".csv"),
      fileInput("samples", "样本信息表（CSV）", accept = ".csv")
    ),
    mainPanel(
      
      tabsetPanel(
        tabPanel("样本质控", tableOutput("sample_qc")),
        tabPanel("基因丰度", selectizeInput("gene", "搜索基因", choices = NULL),
                 uiOutput("group_ui"), plotOutput("abundance"), tableOutput("values")),
        tabPanel("火山图",
          fileInput("diff_file", "差异结果表（CSV）", accept = ".csv"),
          helpText("log2FC 的正值表示 condition_A 相对 condition_B 升高。"),
          uiOutput("volcano_controls"), textOutput("volcano_count"),
          plotly::plotlyOutput("volcano_plot"))

      )
    )
  )
)

server <- function(input, output, session) {
  diff_data <- reactive({
    validate(need(input$diff_file, "请上传差异结果表。"))
    x <- tryCatch(read.csv(input$diff_file$datapath, check.names = FALSE,
                           colClasses = "character", fileEncoding = "UTF-8-BOM"),
                  error = function(e) NULL)
    validate(need(!is.null(x), "无法读取 CSV，请检查编码和分隔符。"))
    required <- c("condition_A", "condition_B", "protein_id", "log2FC")
    missing <- setdiff(required, names(x))
    validate(need(!length(missing), paste("缺少列", paste(missing, collapse = ", "))),
             need(!anyDuplicated(names(x)), "请修正重复列名。"),
             need(any(c("p_value", "padj") %in% names(x)), "需要 p_value 或 padj 列。"),
             need(nrow(x) > 0L, "文件没有数据行。"))
    for (field in intersect(c("condition_A", "condition_B", "cell_line"), names(x))) {
      x[[field]] <- trimws(x[[field]])
      validate(need(all(!is.na(x[[field]]) & nzchar(x[[field]])),
                    paste(field, "含空值，请补全。")))
    }
    x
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

  long_data <- reactive({
    validate(need(input$proteins, "请上传蛋白定量表。"))
    validate(need(input$samples, "请上传样本信息表。"))
    
    tryCatch({
      proteins <- read.csv(input$proteins$datapath, check.names = FALSE)
      samples <- read.csv(input$samples$datapath, check.names = FALSE,
                          colClasses = "character")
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
  output$abundance <- renderPlot({
    x <- values()
    keep <- is.finite(x$intensity) & x$intensity > 0
    validate(need(any(keep), "该蛋白组没有正的有限 LFQ 强度。"))
    group <- factor(x$condition[keep], levels = unique(x$condition))
    stripchart(split(log2(x$intensity[keep]), group), vertical = TRUE,
               method = "stack", pch = 19, col = "#237478", main = input$gene,
               xlab = "实验条件", ylab = "log2(LFQ intensity)")
    mtext("仅绘制正强度；下表保留原始值", side = 3, cex = 0.8)
  })

  output$sample_qc <- renderTable({
    qc <- summarise_sample_qc(long_data())
    qc[order(-qc$zero_pct), ]
  }, digits = 1)
}

shinyApp(ui, server)


