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
      h3("样本质控"),
      tableOutput("sample_qc")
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
  
  output$sample_qc <- renderTable({
    qc <- summarise_sample_qc(long_data())
    qc[order(-qc$zero_pct), ]
  }, digits = 1)
}

shinyApp(ui, server)