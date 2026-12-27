# Figure 2 | Accuracy and paired gains across prompt conditions
# Run from the repository root with Rscript --vanilla run.R 2.
# Input checks, version labels and file paths are handled by run.R and R/study.R.
render_figure <- function(study, out, font, use_quartz) {
  library(grid)
  data <- study$master
  models <- study$models
  conditions <- study$conditions
  stem <- file.path(out, "Figure_2")
  modelCols <- c(M01="#175997", M02="#E18125", M03="#008978", M04="#9B519B",
                 M05="#C8384D", M06="#47A3CB", M07="#888F1D", M08="#574091",
                 M09="#C17B94", M10="#344851")
  stopifnot(identical(names(modelCols),sprintf("M%02d",1:10)), !anyDuplicated(modelCols))
  ids <- sort(unique(data$item_id))
  row <- match(data$item_id,ids)
  model <- match(data$model_version,models)
  condition <- match(data$test_condition,conditions)
  pick <- function(x) {
    x <- trimws(x)
    stopifnot(all(grepl("^[A-D]([.] |$)",x)))
    substr(x,1,1)
  }
  gold <- pick(data$textbook_answer)
  stopifnot(!anyNA(data),!anyNA(model),!anyNA(condition),nrow(data)==35250L,length(ids)==1175L,
            all(table(row,model,condition)==1L),all(gold==gold[match(row,row)]),
            all(data$answer_match==(gold==pick(data$model_answer))))
  score <- array(NA_real_,c(length(ids),length(models),3L))
  score[cbind(row,model,condition)] <- data$answer_match
  base <- score[,,1]
  cn <- score[,,2]
  en <- score[,,3]
  pooled <- (cn + en)/2
  stopifnot(sum(base)==9135,sum(cn)==9420,sum(en)==9530,
            sum(cn[,match("DeepSeek-V4-Pro",models)])==700)

  # 面板 a 的四列共用同一色阶。先将两种有指令条件逐题取平均，再汇总到模型。
  rates <- 100*cbind(colMeans(base),colMeans(pooled),colMeans(cn),colMeans(en))
  # 汇总行按 10 个模型等权计算，保留原始精度直至显示。
  means <- 100*c(mean(base),mean(pooled),mean(cn),mean(en))
  stopifnot(max(abs(means-colMeans(rates)))<1e-10,
            abs(means[2]-mean(means[3:4]))<1e-10)
  palette <- colorRamp(c("#F1F3FA","#D4E3F2","#92B8DD","#4476B0","#243361"))
  cells <- function(value) {
    level <- pmin(255, pmax(0, floor(256*(value-35)/65)))/255
    rgb <- palette(level)/255
    lin <- ifelse(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)^2.4)
    light <- sum(lin*c(.2126,.7152,.0722))
    c(grDevices::rgb(rgb[1],rgb[2],rgb[3]),if (light<=.168) "white" else if (light>.22) "#0C1F2A" else "#040B13")
  }

  # 与 NumPy default_rng(1214) 使用相同的题号抽样序列。
  # 初始状态和增量是种子 1214 的 PCG64 参数，按 16 位低字在前保存。
  # R 默认的随机数流不同，直接 set.seed(1214) 会改变区间端点。
  item_draws <- function(n, count) {
    state <- c(64887,50665,40902,16097,59546,53724,20761,59128)
    step <- c(63045,40908,57188,17285,23972,8134,60677,9056)
    inc <- c(62609,59732,22850,61164,60077,10404,21850,36470)
    # 分块推进 128 位状态。每个乘积及累加和均可由双精度精确表示。
    advance <- function(x, mul, plus) {
      z <- matrix(0,nrow(x),8L)
      carry <- 0
      for (j in 1:8) {
        v <- carry + plus[j]
        for (i in seq_len(j)) v <- v + x[,i] * mul[j+1-i]
        carry <- floor(v/65536)
        z[,j] <- v - carry * 65536
      }
      z
    }
    states <- advance(matrix(state,1),step,inc)
    for (i in 1:15) {
      states <- rbind(states,advance(states,step,inc))
      inc <- as.vector(advance(matrix(inc,1),step,inc))
      step <- as.vector(advance(matrix(step,1),step,numeric(8)))
    }
    block <- nrow(states)
    pos <- 0L
    idx <- integer(count)
    while (pos < count) {
      # PCG XSL-RR 输出的低、高 32 位依次映射到题号，并剔除取模偏差。
      words <- bitwXor(states[,1:4], states[,5:8])
      words <- c(words,words)
      rot <- floor(states[,8] / 1024)
      at <- seq_len(block) + block * floor(rot/16)
      divisor <- 2^(rot %% 16)
      extract <- function(i) {
        x <- words[i] + 65536*(words[i+block] + 65536*words[i+2*block])
        floor(x/divisor) %% 2^32
      }
      v <- as.vector(rbind(extract(at),extract(at+2*block))) * n
      hi <- floor(v/2^32)
      good <- hi[v-hi*2^32 >= (2^32 %% n)]
      take <- min(length(good),count-pos)
      idx[pos+seq_len(take)] <- as.integer(1+good[seq_len(take)])
      pos <- pos + take
      if (pos < count) states <- advance(states,step,inc)
    }
    idx
  }
  # 同一道题的所有模型与指令条件同步重抽样，区间使用线性插值百分位数。
  bootstrap_ci <- function(x, B=20000L) {
    n <- nrow(x)
    ix <- matrix(item_draws(n,n*B),n,B)
    stopifnot(identical(ix[1:6,1],c(439L,1131L,1070L,962L,745L,473L)))
    t(vapply(seq_len(ncol(x)),function(j) {
      sim <- colMeans(matrix(x[,j][ix],n,B))*100
      unname(quantile(sim,c(.025,.975),type=7))
    },numeric(2)))
  }

  # 面板 b：基线、两种有指令条件的均值，以及逐题配对增幅。
  values_b <- cbind(rowMeans(base),rowMeans(pooled),rowMeans(pooled-base))
  est_b <- colMeans(values_b)*100
  ci_b <- bootstrap_ci(values_b)
  print(round(cbind(estimate=est_b,lower=ci_b[,1],upper=ci_b[,2]),4))

  # 面板 c：逐题计算中文及英文指令相对无指令的平均增幅，单位为百分点。
  values_c <- cbind(Chinese=rowMeans(cn-base),English=rowMeans(en-base))
  est_c <- colMeans(values_c)*100
  ci_c <- bootstrap_ci(values_c)
  print(round(cbind(estimate=est_c,lower=ci_c[,1],upper=ci_c[,2]),4))

  # 面板 d：两种指令的得分先逐题取均值，再与无指令比较。10 个模型始终同步抽题。
  gain <- pooled-base
  colnames(gain) <- models
  est_d <- colMeans(gain)*100
  overall <- mean(gain)*100
  ci_d <- bootstrap_ci(gain)
  print(round(cbind(estimate=est_d,lower=ci_d[,1],upper=ci_d[,2]),4))
  # 对各模型的平均增幅是否相同作联合 Wald 检验，以最后一个模型为参照。
  contrast <- sweep(gain[,-ncol(gain)],1,gain[,ncol(gain)],"-")
  mu <- colMeans(contrast)
  wald <- nrow(gain)*drop(crossprod(mu,solve(cov(contrast),mu)))
  message(sprintf("Wald chi-square(%d) = %.6f, P = %.6g",length(mu),wald,
                  pchisq(wald,length(mu),lower.tail=FALSE)))

  # ---- 组合画布：190 × 159 mm，坐标以左上角为原点，单位为毫米 ----
  W <- 190
  H <- 159
  ink <- "#182D40"
  muted <- "#485C6C"
  guide <- "#DBE3E9"     # b、c、d 的网格线颜色
  guide_a <- "#AABACC"   # a 面板的分隔线颜色
  cl <- c("#66718A","#345C9F","#00788E","#BD373B")
  mm <- function(x) unit(x,"mm")

  # 四个面板在组合画布上的偏移（毫米）。a 的坐标本来就是组合图左上角坐标。
  OX <- list(a=0,       b=95,      c=0,      d=94.996)
  OY <- list(a=0,       b=0,       c=75.684, d=75.684)

  # 面板绘图小工具：各面板脚本里的 text_at / segment / square / dot 都接受面板内局部坐标，
  # 这里统一加上 (ox, oy) 后画到 190 × 159 mm 的全局画布上。
  # 微调字体基线，使各面板标题和表格行与原图对齐。
  panel_tools <- function(ox, oy, adjust=TRUE) {
    list(
      text = function(x,y,label,size,color=ink,bold=FALSE,align="centre",angle=0,box=FALSE) {
        y <- y - if (adjust && angle == 0) .10*size*25.4/72 else 0
        g <- textGrob(label,x=mm(ox+x),y=mm(H-(oy+y)),rot=angle,just=c(align,"centre"),
                      gp=gpar(fontfamily=font,fontsize=size,col=color,
                              fontface=if (bold) "bold" else "plain"))
        if (box) grid.rect(x=mm(ox+x),y=mm(H-(oy+y)),width=grobWidth(g)+mm(.9),
                           height=grobHeight(g)+mm(.85),gp=gpar(fill="white",col=NA))
        grid.draw(g)
      },
      segment = function(x0,y0,x1,y1,col=guide,pt=.55,lty=1,lineend="butt")
        grid.segments(mm(ox+x0),mm(H-(oy+y0)),mm(ox+x1),mm(H-(oy+y1)),
                      gp=gpar(col=col,lwd=pt*96/72,lty=lty,lineend=lineend)),
      square = function(x,y,w,h,col,edge=NA,pt=.85)
        grid.rect(mm(ox+x),mm(H-(oy+y)),mm(w),mm(h),gp=gpar(fill=col,col=edge,lwd=pt*96/72)),
      dot = function(x,y,r,color)
        grid.circle(mm(ox+x),mm(H-(oy+y)),mm(r),gp=gpar(col=NA,fill=color))
    )
  }

  # ---- 面板 a：不同作答条件下的模型准确率 ----
  draw_a <- function() {
    t <- panel_tools(OX$a,OY$a,adjust=TRUE)
    text_at <- t$text; square <- t$square
    text_at(3.04,5.565,"a",12.5,bold=TRUE,align="left")
    text_at(3.04+6.46,5.565,"Model accuracy by condition (%)",9.55,bold=TRUE,align="left")

    # 与 190 × 159 mm 组合图的左上面板共用坐标。
    dx <- 190*.317/4.14
    dy <- 159*.294/10
    x_at <- function(x) 190*.164+(x+.5)*dx
    y_at <- function(y) 159*(1-.585-.294)+(9.5-y)*dy
    xs <- x_at(c(0,1,2.14,3.14))
    for (j in 1:4) {
      text_at(xs[j],if (j==4) 13.54 else 13.79,c("No","With","Chinese","English")[j],6.95,cl[j])
      text_at(xs[j],16.55,"instructions",6.95,cl[j])
    }
    for (i in seq_along(models)) {
      y <- y_at(10-i)
      square(x_at(-2.43+.036),y,.072*dx,.60*dy,modelCols[i])
      text_at(x_at(-2.29),y,sprintf("M%02d",i),6.45,muted,TRUE,"left")
      text_at(x_at(-1.89),y,models[i],6.35,align="left")
      for (j in 1:4) {
        colors <- cells(rates[i,j])
        square(xs[j],y,dx,dy,colors[1],"white")
        text_at(xs[j],y,sprintf("%.2f",rates[i,j]),7.62,colors[2])
      }
    }

    rule <- mm(H-y_at(-.665))
    grid.segments(mm(x_at(-2.43)),rule,mm(x_at(3.64)),rule,
                  gp=gpar(col=guide_a,lwd=.57*96/72,lineend="square"))
    text_at(x_at(-2.29),y_at(-1.22),"Mean (10 models)",7.32,ink,TRUE,"left")
    for (j in 1:4) {
      text_at(xs[j],y_at(-1.22),sprintf("%.2f",means[j]),7.86,cl[j],TRUE)
    }
  }

  # ---- 面板 b：总体准确率及其配对置信区间 ----
  draw_b <- function() {
    t <- panel_tools(OX$b,OY$b)
    text_at <- t$text; segment <- t$segment; square <- t$square; dot <- t$dot
    text_at(3.42,5.565,"b",12.5,bold=TRUE,align="left")
    text_at(3.42+6.46,5.565,"Overall accuracy",9.55,bold=TRUE,align="left")

    x <- function(i) 15.01+(i+.5)*76.38/2
    y <- function(v) 15.105+(85.8-v)*49.767/10.8
    for (v in seq(75,85,2)) {
      segment(x(-.5),y(v),x(1.5),y(v))
      text_at(x(-.5)-1.38,y(v),v,7.25,muted,align="right")
    }
    segment(x(-.5),y(75),x(1.5),y(75),"#95A4AF",.65)
    text_at(7.8,y(80.4),"Accuracy (%)",7.6,muted,angle=90)
    for (i in 1:2) {
      a <- x(i-1)
      text_at(a,y(75)+2.65,c("No instructions","With instructions")[i],7.25,muted)
      segment(a,y(ci_b[i,1]),a,y(ci_b[i,2]),cl[i],1.25)
      for (v in ci_b[i,]) segment(a-1.164,y(v),a+1.164,y(v),cl[i],1.15)
      if (i==1) square(a,y(est_b[i]),2.36,2.36,cl[i]) else dot(a,y(est_b[i]),1.18,cl[i])
      text_at(a,y(ci_b[i,2]+.67),sprintf("%.2f%%",est_b[i]),8.8,cl[i],TRUE,box=TRUE)
    }
    grid.lines(mm(OX$b+x(c(0,0,1,1))),mm(H-(OY$b+y(c(83.97,84.34,84.34,83.97)))),
               gp=gpar(col=ink,lwd=.8*96/72,linejoin="mitre"))
    text_at(x(.5),y(85.18),sprintf("+%.2f percentage points",est_b[3]),8.15,bold=TRUE,box=TRUE)
  }

  # ---- 面板 c：不同指令语言的总体增幅 ----
  draw_c <- function() {
    t <- panel_tools(OX$c,OY$c)
    text_at <- t$text; segment <- t$segment; dot <- t$dot
    text_at(3.04,5.565,"c",12.5,bold=TRUE,align="left")
    text_at(3.04+6.46,5.565,"Overall gain by instruction language",9.55,bold=TRUE,align="left")

    x <- function(v) 31.16+(v+.12)*60.23/5.3
    y <- function(v) 17.331+(1.6-v)*44.838/2.15
    for (v in 0:5) {
      segment(x(v),y(-.55),x(v),y(1.6))
      text_at(x(v),64.75,v,7.25,muted)
    }
    segment(x(0),y(-.55),x(0),y(1.6),"#7C909F",.85)
    segment(x(-.12),y(-.55),x(5.18),y(-.55),"#95A4AF",.65)
    text_at(x(2.53),68.62,"Accuracy gain (percentage points)",7.6,muted)
    for (i in 1:2) {
      color <- cl[i+2]
      b <- y(2-i)
      a <- x(est_c[i])
      text_at(x(-.12)-1.38,b,c("Chinese instructions","English instructions")[i],7.25,color,align="right")
      segment(x(ci_c[i,1]),b,x(ci_c[i,2]),b,color,1.35)
      for (v in ci_c[i,]) segment(x(v),b-1.13,x(v),b+1.13,color,1.1)
      if (i==1) dot(a,b,1.15,color) else {
        grid.polygon(mm(OX$c+a+c(0,1.6,0,-1.6)),mm(H-(OY$c+b+c(-1.6,0,1.6,0))),gp=gpar(col=NA,fill=color))
      }
      text_at(a,y(2-i+.33),sprintf("+%.2f  (%.2f–%.2f)",est_c[i],ci_c[i,1],ci_c[i,2]),8.15,color,TRUE,box=TRUE)
    }
  }

  # ---- 面板 d：各模型的准确率增幅 ----
  draw_d <- function() {
    t <- panel_tools(OX$d,OY$d)
    text_at <- t$text; segment <- t$segment; square <- t$square; dot <- t$dot
    text_at(3.42,5.565,"d",12.5,bold=TRUE,align="left")
    text_at(3.42+6.46,5.565,"Accuracy gain by model",9.55,bold=TRUE,align="left")

    x <- function(v) 31.35+v*33.82/7
    y <- function(v) 17.331+(9.5-v)*4.4838
    for (j in seq(2,10,2)) square(47.69,y(10-j),88.54,4.4838,"#E9EFF7")
    for (v in c(0,2,4,6)) {
      segment(x(v),y(-.5),x(v),y(9.5))
      text_at(x(v),64.75,v,7.25,muted)
    }
    segment(x(0),y(-.5),x(7),y(-.5),"#95A4AF",.65)
    segment(x(overall),y(9.5),x(overall),y(-.5),cl[1],.95,"43")
    text_at(x(overall),y(10.22),sprintf("Overall +%.2f",overall),7,muted)
    text_at(x(9.90),y(10.22),"Gain (95% CI)",7.1,muted)
    text_at(x(3.5),68.62,"Accuracy gain (percentage points)",7.6,muted)
    for (i in seq_along(models)) {
      b <- y(10-i)
      square(3.66,b,1.06,2.78,modelCols[i])
      text_at(x(-5.42),b,sprintf("M%02d",i),6.45,muted,TRUE,"left")
      text_at(x(-4.16),b,models[i],6.35,align="left")
      segment(x(ci_d[i,1]),b,x(ci_d[i,2]),b,muted,1.08)
      for (v in ci_d[i,]) segment(x(v),b-.76,x(v),b+.76,muted,.85)
      dot(x(est_d[i]),b,1.01,"white")
      dot(x(est_d[i]),b,.9,modelCols[i])
      text_at(x(9.90),b,sprintf("%.2f (%.2f–%.2f)",est_d[i],ci_d[i,1],ci_d[i,2]),6.99)
    }
  }

  draw <- function() {
    grid.newpage()
    draw_a()
    draw_b()
    draw_c()
    draw_d()
    grid.segments(mm(3.04), mm(H-75.525), mm(W-3.04), mm(H-75.525),
                  gp=gpar(col=guide, lwd=.70*96/72, lineend="butt"))
    grid.text("Figure 2", mm(W/2), mm(5.44),
              gp=gpar(fontfamily=font, fontsize=10.15, fontface="bold", col=ink))
  }
  render <- function(type) {
    f <- paste0(stem,".",type)
    if (type=="tiff") {
      ragg::agg_tiff(f,width=W,height=H,units="mm",res=600,
                     compression="lzw",background="white")
    } else if (use_quartz) {
      quartz(type="pdf",file=f,width=W/25.4,height=H/25.4,family=font,bg="white")
    } else {
      cairo_pdf(f,width=W/25.4,height=H/25.4,family=font,bg="white")
    }
    on.exit(invisible(dev.off()))
    draw()
  }
  render("pdf")
  render("tiff")
  message("Wrote Figure_2.pdf and .tiff")
}
