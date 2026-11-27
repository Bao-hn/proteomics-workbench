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
                 uiOutput("group_ui"), plotOutput("abundance"), tableOutput("values"))
      )
    )
  )
)

server <- function(input, output, session) {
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

