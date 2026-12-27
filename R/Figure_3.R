# Figure 3 | Answer stability, corrections and new errors
# Run from the repository root with Rscript --vanilla run.R 3.
# Input checks, version labels and file paths are handled by run.R and R/study.R.
render_figure <- function(study, out, font, use_quartz) {
  library(grid)
  z <- study$master
  models <- study$models
  conditions <- study$conditions
  mid <- sprintf("M%02d", seq_along(models))
  z$model_version <- factor(z$model_version,levels=models)
  z$test_condition <- factor(z$test_condition,levels=conditions)
  ids <- sort(unique(z$item_id))
  pick <- function(x){
    x <- trimws(x)
    stopifnot(all(grepl("^[A-D]([.] |$)",x)))
    substr(x,1,1)
  }
  stopifnot(length(ids)==1175L,nrow(z)==35250L,!anyNA(z),
            all(table(z$item_id,z$model_version,z$test_condition)==1L),
            all(z$answer_match==(pick(z$textbook_answer)==pick(z$model_answer))),
            all(tapply(pick(z$textbook_answer),z$item_id,function(v)length(unique(v)))==1L))
  z <- z[order(z$item_id,z$model_version,z$test_condition),]
  # 每组按无指令、中文指令、英文指令排序。
  pair <- data.frame(item_id=z$item_id[seq(1,nrow(z),3)],model_id=rep(mid,length(ids)),
                     key=pick(z$textbook_answer)[seq(1,nrow(z),3)])
  pair[c("base","zh","en")] <- as.data.frame(matrix(pick(z$model_answer),ncol=3,byrow=TRUE))
  stopifnot(nrow(pair) == 11750L)

  # 2a. 面板 a：选项变化（不限于正误变化，答错后换成另一错误选项也计入）。
  pair$changed <- with(pair, base != zh | base != en)
  chg <- pair[pair$changed,]
  chg$model <- factor(models[match(chg$model_id,mid)],levels=models)
  chg$event <- with(chg,factor(ifelse(base==key,"New error",
                    ifelse(zh==key|en==key,"Correction","Still incorrect")),
                    levels=c("Correction","New error","Still incorrect")))
  chg$condition <- with(chg,factor(ifelse(base!=zh & base!=en,"Both",
                    ifelse(base!=zh,"Chinese only","English only")),
                    levels=c("Chinese only","Both","English only")))
  arr <- xtabs(~model+event+condition,chg)
  AB <- apply(arr,1:2,sum); BC <- apply(arr,2:3,sum)
  st <- c(with(pair,sum(!changed & base==key)),with(pair,sum(!changed & base!=key)),nrow(chg))
  stopifnot(all(st==c(8876,2002,872)),all(rowSums(BC)==c(608,259,5)),all(colSums(BC)==c(243,351,278)),
            all(colSums(AB)==rowSums(BC)))

  # 2b. 面板 b、c、e：以无指令作答为基线，按模型分别计算纠错和新增错误。
  by_model <- function(correction) {
    s <- pair[(pair$base != pair$key) == correction, ]
    ci <- if (correction) s$zh == s$key else s$zh != s$key
    ei <- if (correction) s$en == s$key else s$en != s$key
    tot <- function(v) as.integer(tapply(v, factor(s$model_id, levels = mid), sum))
    nc <- tot(ci)
    ne <- tot(ei)
    n <- tot(rep(1L, nrow(s)))
    # 双侧精确 McNemar 检验，仅用两种指令下不一致的配对。
    u <- tot(ci & !ei)
    v <- tot(ei & !ci)
    exact <- mapply(function(x, y) {
      if (x + y == 0L) 1 else stats::binom.test(x, x + y, p = 0.5)$p.value
    }, u, v)
    data.frame(model_id = mid, N = n, zh = nc, en = ne,
               zh_pct = 100 * nc / n, en_pct = 100 * ne / n,
               zh_minus_en_pp = 100 * (nc - ne) / n, p_exact = exact)
  }
  C <- by_model(TRUE)
  E <- by_model(FALSE)
  stopifnot(all(C$N + E$N == 1175), sum(C$N) == 2615, sum(E$N) == 9135,
            sum(C$zh) == 439, sum(C$en) == 508, sum(E$zh) == 154, sum(E$en) == 113)
  # 对 10 个模型的两项指标合计 20 次检验统一进行 BH 校正。
  adjusted <- stats::p.adjust(c(C$p_exact, E$p_exact), method = "BH")
  C$p_BH20 <- head(adjusted, length(mid))
  E$p_BH20 <- tail(adjusted, length(mid))
  stopifnot(identical(as.integer(which(C$p_BH20<.05)),c(2L,3L,4L,8L,9L)),
            identical(as.integer(which(E$p_BH20<.05)),c(1L,5L,6L,7L,9L,10L)))

  # 2c. 面板 d：两种语言下纠错、新增错误的重叠情况。
  # 交集为两种语言下都发生该事件的组数，分母为至少发生一次该事件的组数。
  overlap <- function(correction) {
    s <- pair[(pair$base != pair$key) == correction, ]
    zh <- if (correction) s$zh == s$key else s$zh != s$key
    en <- if (correction) s$en == s$key else s$en != s$key
    data.frame(zh = sum(zh), en = sum(en), zh_only = sum(zh & !en),
               both = sum(zh & en), en_only = sum(en & !zh))
  }
  po <- rbind(overlap(TRUE), overlap(FALSE))
  stopifnot(all(po$zh == c(439, 154)), all(po$en == c(508, 113)),
            all(po$both == c(339, 8)), all(po$zh_only + po$both + po$en_only == c(608, 259)))

  # 3. 五个面板共用的字号、配色与画布（毫米）。
  ink <- "#182D40"
  subink <- "#384758"
  rule <- "#D9E2EB"
  cn <- "#00788E"
  en <- "#BD373B"
  bothInk <- "#525064"
  orange <- "#C26924"
  graph <- "#647E99"
  neutral <- "#F7F7F7"
  modelCols <- c(M01="#175997",M02="#E18125",M03="#008978",M04="#9B519B",
                 M05="#C8384D",M06="#47A3CB",M07="#888F1D",M08="#574091",
                 M09="#C17B94",M10="#344851")
  stopifnot(identical(names(modelCols),mid),!anyDuplicated(modelCols))
  family <- font
  mm <- function(v)unit(v,"mm")
  # 组合画布采用原图的页高、分隔线和三排面板的起点。
  W <- 190
  H <- 237.4
  OX <- c(a=0,  b=0, c=80, d=0, e=80)
  OY <- c(a=0,  b=66.3, c=66.3, d=159.5, e=159.5)

  # 面板绘图小工具：各面板脚本里 X(v)=v+4、Y(v)=H−v−2（各自局部画布），
  # 这里统一加上 (ox, oy) 后画到组合画布上。
  helpers <- function(ox, oy) {
    X <- function(v) mm(ox + v + 4)
    Y <- function(v) mm(H - (oy + v + 2))
    list(
      X = X, Y = Y,
      txt = function(x,y,t,s=7.5,c=ink,b=FALSE,j="centre",rot=0){
        grid.text(t,X(x),Y(y),just=c(j,"centre"),rot=rot,
            gp=gpar(fontfamily=family,fontsize=s,col=c,fontface=if(b)2 else 1))
      },
      seg = function(x,y,x2,y2,cc=rule,w=.83,lty=1){
        grid.segments(X(x),Y(y),X(x2),Y(y2),gp=gpar(col=cc,lwd=w,lty=lty,lineend="butt"))
      },
      box = function(x,y,w,h,cc,edge=NA,lwd=.6){
        grid.rect(X(x),Y(y),mm(w),mm(h),just=c("left","top"),gp=gpar(fill=cc,col=edge,lwd=lwd))
      },
      circ = function(x,y,r,cc,edge=NA,w=.72){
        grid.circle(X(x),Y(y),mm(r),gp=gpar(fill=cc,col=edge,lwd=w))
      },
      poly = function(x,y,cc,edge=NA,w=.68){
        grid.polygon(X(x),Y(y),gp=gpar(fill=cc,col=edge,lwd=w,linejoin="round"))
      }
    )
  }

  # ---- 面板 a：各指令条件下的作答稳定性及选项变化流向 ----
  panel_a <- function(){
    h <- helpers(OX["a"],OY["a"])
    txt <- h$txt; seg <- h$seg; box <- h$box; poly <- h$poly
    headp <- function(letter,title,x=0,y=4){
      txt(x,y,letter,12.8,ink,TRUE,"left");txt(x+6.2,y,title,9.25,ink,TRUE,"left")
    }
    fade <- function(color,alpha)adjustcolor(color,alpha.f=alpha)
    fmt <- function(v) formatC(v,big.mark=",",format="d")
    # Smooth ribbons preserve count-proportional widths throughout each interval.
    ribbon <- function(x1,x2,y1,y2,h,col){
     t <- seq(0,1,length.out=90)
     x <- x1+(x2-x1)*t
     y <- y1+(y2-y1)*(3-2*t)*t^2
     poly(c(x,rev(x)),c(y,rev(y+h)),col)
    }
    headp("a","Answer stability across instruction conditions")
    txt(181.8,4,"10 models  ×  1,175 questions",8,subink,FALSE,"right")
    txt(23.1,11.4,"All 11,750 model–question pairs",8.1,ink,TRUE)
    share <- st/sum(st)
    palette <- c("#40546B","#B7C6D6","#83649C")
    theta <- c(0,cumsum(share))*2*pi
    for(i in 1:3){
      ang <- seq(theta[i]+.0075,theta[i+1]-.0075,length.out=220)
      rad <- c(rep(13.75,length(ang)),rep(10.0,length(ang)))
      ang <- c(ang,rev(ang))
      poly(23.1+rad*sin(ang),30.0-rad*cos(ang),palette[i])
    }
    txt(23.1,28.6,sprintf("%.2f%%",100*sum(share[1:2])),11.5,ink,TRUE)
    txt(23.1,33.2,"Unchanged",7.4,subink)
    for(i in 1:3){
      y <- 48.2+5.8*(i-1)
      box(.2,y-1.15,2.3,2.3,palette[i])
      txt(3.7,y,c("Same correct option","Same wrong option","Changed option")[i],7.1,ink,FALSE,"left")
      txt(34.8,y,fmt(st[i]),7.25,subink,FALSE,"right")
      txt(46.2,y,sprintf("%.2f%%",100*share[i]),7.45,ink,TRUE,"right")
    }
    seg(48.5,9.6,48.5,62.0)
    # The two gaps around the middle column keep every label off the flow paths.
    txt(50.1,11.4,"Model version",7.95,ink,TRUE,"left")
    txt(82.9,11.4,"n",7.75,ink,TRUE,"right")
    txt(119.7,11.4,"872 pairs with a changed option",7.95,ink,TRUE)
    txt(181.9,11.4,"Option changed under",7.8,ink,TRUE,"right")
    lo <- 16.25; bottom <- 62.25; sc <- 25.5/nrow(chg)
    pos <- function(v,g)lo+c(0,head(cumsum(v),-1))*sc+g*(seq_along(v)-1)
    na <- rowSums(AB); nb <- rowSums(BC); nc <- colSums(BC)
    a <- pos(na,(bottom-lo-sc*sum(na))/9)
    b <- c(lo,40.0,58.55)
    r <- pos(nc,(bottom-lo-sc*sum(nc))/2)
    col <- c("#275AA0","#AE5017","#81659D")
    solid <- c("#275AA0","#AE5017","#695180")
    x1 <- 86.7; m1 <- 108.6; m2 <- 131.8; x2 <- 152.8
    aa <- a; bb <- b
    for(i in seq_along(na))for(j in 1:3){
      hh <- AB[i,j]*sc
      if(hh>0)ribbon(x1,m1,aa[i],bb[j],hh,fade(modelCols[i],.54))
      aa[i] <- aa[i]+hh;bb[j] <- bb[j]+hh
    }
    bb <- b; rr <- r
    for(i in 1:3)for(j in 1:3){
      hh <- BC[i,j]*sc
      if(hh>0)ribbon(m2,x2,bb[i],rr[j],hh,fade(col[i],c(.57,.63,.97)[i]))
      bb[i] <- bb[i]+hh; rr[j] <- rr[j]+hh
    }
    stopifnot(max(abs(aa-(a+na*sc)))<1e-8,max(abs(rr-(r+nc*sc)))<1e-8)
    for(i in seq_along(na)){
      hh <- na[i]*sc; y <- a[i]+hh/2
      box(x1-1.85,a[i],1.85,hh,modelCols[i])
      txt(50.1,y,mid[i],6.45,subink,TRUE,"left")
      txt(55.9,y,models[i],6.52,ink,FALSE,"left")
      txt(82.9,y,na[i],7.25,subink,TRUE,"right")
    }
    for(i in 1:3){
      hh <- nb[i]*sc;y <- b[i]+hh/2
      box(m1,b[i],1.55,hh,solid[i])
      box(m2-1.55,b[i],1.55,hh,solid[i])
      txt((m1+m2)/2,y-2.15,c("Corrections","New errors","Still incorrect")[i],7.35,ink,TRUE)
      txt((m1+m2)/2,y+2.15,nb[i],10.2,solid[i],TRUE)
      hh <- nc[i]*sc;y <- r[i]+hh/2;cc <- c(cn,bothInk,en)[i]
      box(x2,r[i],1.9,hh,cc)
      txt(156.5,y,c("Chinese only","Both","English only")[i],7.3,cc,TRUE,"left")
      txt(181.9,y,nc[i],7.75,cc,TRUE,"right")
    }
  }

  # ---- 面板 b：各模型新增错误和纠错的题数 ----
  panel_b <- function(){
   h <- helpers(OX["b"],OY["b"])
   txt <- h$txt; seg <- h$seg; box <- h$box
   headp <- function(letter,title,x=0,y=4){
     txt(x,y,letter,12.8,ink,TRUE,"left");txt(x+6.2,y,title,9.25,ink,TRUE,"left")
   }
   headp("b","New errors and corrections by model")
   for(i in 1:2){
    dx <- c(.35,38.25)[i];co <- c(cn,en)[i]
    box(dx,10.45,4.5,2.45,co)
    txt(dx+6,11.7,c("Chinese instructions","English instructions")[i],7.45,ink,FALSE,"left")
   }
   plotX <- function(n) 19.8+((n+50)/140)*48.2
   txt(.4,20.8,"Model",7.6,subink,TRUE,"left")
   txt(25.6,17.9,"New errors",7.5,subink,TRUE)
   txt(55.1,17.9,"Corrections",7.5,subink,TRUE)
   top <- 25.7;stp <- 5.65;end <- top+stp*11
   rows <- top+(1:11-.5)*stp
   for(i in seq(2,10,2))box(0,rows[i]-stp/2,74,stp,neutral)
   box(0,rows[11]-stp/2,74,stp,"#E4EDF7")
   seg(0,top,74,top);seg(0,end,74,end)
   for(k in seq(-40,80,20)){
     t <- plotX(k)
     seg(t,top,t,end-stp,if(k==0)graph else rule,if(k==0)1.05 else .65)
     txt(t,22.75,abs(k),7.05,subink)
   }
   for(i in 1:11){
    yy <- rows[i]
    if(i<11){
      box(.12,yy-1.77,1.35,3.54,modelCols[i])
      txt(2.60,yy,mid[i],7.18,ink,TRUE,"left")

    }else txt(.45,yy,"All",7.8,ink,TRUE,"left")
    for(lang in 1:2){
     key <- c("zh","en")[lang]
     co <- c(cn,en)[lang]; y <- yy+c(-1.31,1.31)[lang]
     loss <- if(i<11)E[[key]][i] else sum(E[[key]])
     gain <- if(i<11)C[[key]][i] else sum(C[[key]])
     if(i<11){
      if(loss>0)box(plotX(-loss),y-.97,plotX(0)-plotX(-loss),1.94,co)
      if(gain>0)box(plotX(0),y-.97,plotX(gain)-plotX(0),1.94,co)
     }else{
      txt(43.50,y,c("Chinese","English")[lang],7.0,co,TRUE)
     }
     txt(14.65,y,loss,7.05,co,i==11)
     txt(71.13,y,gain,7.05,co,i==11)
    }
   }
   seg(plotX(0),top,plotX(0),end-stp,subink,.53)
  }

  # ---- 面板 c：中文与英文指令下的纠错率及新增错误率之差 ----
  panel_c <- function(){
    h <- helpers(OX["c"],OY["c"])
    txt <- h$txt; seg <- h$seg; poly <- h$poly; circ <- h$circ; X <- h$X; Y <- h$Y
    mun <- function(v)sub("-","−",as.character(v))
    headp <- function(letter,title,x=0,y=4){
      txt(x,y,letter,12.8,ink,TRUE,"left");txt(x+6.2,y,title,9.25,ink,TRUE,"left")
    }
    # Paired butterfly glyphs.
    leaf <- function(x,y,side,up,w,h,fill,edge=NA,lw=.50,veins=FALSE){
      t <- seq(0,1,length.out=60)
      bez <- function(a,b,c,d) (1-t)^3*a+3*(1-t)^2*t*b+3*(1-t)*t^2*c+t^3*d
      xx <- c(bez(0,.12,.64,.925),bez(.925,1.04,1.00,.84),bez(.84,.62,.22,0))
      yy <- c(bez(0,.66,.975,.975),bez(.975,.97,.49,.26),bez(.26,.04,.05,0))
      poly(x+side*w*xx,y+up*h*yy,fill,edge,lw)
      if(veins && w>2.5){
        xx <- bez(.02,.44,.63,.96)
        yy <- bez(.02,.31,.64,.968)
        grid.lines(X(x+side*w*xx),Y(y+up*h*yy),gp=gpar(col="#FFFFFF93",lwd=.52))
        xx <- bez(.01,.43,.74,.968)
        yy <- bez(.01,.21,.32,.55)
        grid.lines(X(x+side*w*xx),Y(y+up*h*yy),gp=gpar(col="#FFFFFF82",lwd=.40))
      }
    }
    headp("c","Rate differences by model")
    txt(102,4,"Difference (pp) = Chinese − English",7.45,subink,FALSE,"right")
    # The same leaf shape is scaled on BOTH axes by sqrt(abs(pp)/30).
    # Filled area is proportional to the absolute percentage-point difference.
    # Left (−) for a higher rate with English, right (+) for a higher rate with Chinese.
    # Miniatures show which side is colored. No area is encoded in the key.
    for(side in c(-1,1)){
      x <- if(side<0)5.76 else 68.74
      col <- if(side<0)en else cn
      for(u in c(-1,1))for(v in c(-1,1))
        leaf(x+.14*u,13.15+.22*v,u,v,3.74,3.04,if(side==u)col else "#E1E8F0")
      txt(x+5.12,11.32,if(side<0)"Left wings (−)" else "Right wings (+)",7.41,col,TRUE,"left")
      txt(x+5.12,15.04,if(side<0)"Higher rate with English" else "Higher rate with Chinese",6.79,ink,FALSE,"left")
    }
    seg(39.05,9.96,39.05,16.29,rule,.81)
    seg(62.95,9.96,62.95,16.29,rule,.81)
    circ(47.46,11.32,.92,"white",subink,.99)
    txt(52.90,11.32,"0.00",7.41,subink,TRUE)
    txt(51,15.04,"No difference",6.79,ink)
    seg(0,18.43,102,18.43)
    seg(0,50.18,102,50.18)
    fmt <- function(v) if(v==0)"0.00" else mun(sprintf("%+.2f",v))
    diffs <- cbind(C$zh_minus_en_pp,E$zh_minus_en_pp)
    stopifnot(all(abs(diffs)<=30), identical(as.character(C$model_id),mid),
              identical(as.character(E$model_id),mid))
    pitch <- 16.28
    for(row in 0:1) {
      cy <- 34.31+row*31.69
      for(j in 1:2) {
        dr <- c(-1,1)[j]
        y <- cy+dr*9.58
        txt(.05,y-3.22,c("Upper wings","Lower wings")[j],6.76,subink,FALSE,"left")
        txt(.05,y,c("Correction rate","New error rate")[j],7.33,ink,TRUE,"left")
        txt(.05,y+3.22,c("Higher is better","Lower is better")[j],6.72,subink,FALSE,"left")
      }
      txt(.05,cy,"Model",7.1,subink,TRUE,"left")
      for(k in 1:5) {
        i <- k+row*5
        cx <- 20.60+(k-.5)*pitch
        for(j in 1:2){
          v <- diffs[i,j]
          co <- if(v==0) subink else if(v>0) cn else en
          dr <- c(-1,1)[j]
          base <- cy+dr*2.15
          for(u in c(-1,1))leaf(cx,base,u,dr,7.39,6.95,"#F1F4F8","#D3DEE8",.48)
          if(v!=0){
            r <- sqrt(abs(v)/30)
            leaf(cx,base,sign(v),dr,7.39*r,6.95*r,co,veins=TRUE)
          } else circ(cx,base+dr*3.63,.92,"white",subink,.99)
          txt(cx,cy+dr*11.34,fmt(v),7.68,co,TRUE)
        }
        seg(cx-7.19,cy,cx-3.75,cy,modelCols[i],1.07)
        seg(cx+3.75,cy,cx+7.19,cy,modelCols[i],1.07)
        txt(cx,cy,mid[i],7.35,ink,TRUE)
      }
    }
    seg(0,82.2,102,82.2)
    txt(51,85.99,"Colored wing area is proportional to the gap in percentage points (pp).",6.96,subink)
  }

  # ---- 面板 d：中文与英文指令下纠错和新增错误的重叠情况 ----
  panel_d <- function(){
   h <- helpers(OX["d"],OY["d"])
   txt <- h$txt; seg <- h$seg; circ <- h$circ; poly <- h$poly
   headp <- function(letter,title,x=0,y=4){
     txt(x,y,letter,12.8,ink,TRUE,"left");txt(x+6.2,y,title,9.25,ink,TRUE,"left")
   }
   headp("d","Overlap across instruction languages")
   txt(0,11.65,"Changes relative to no instructions",7.55,subink,FALSE,"left")
   for(j in 1:2) {
    v <- po[j,]
    n <- c(v$zh_only,v$both,v$en_only)
    unitarea <- 1.14^2
    r <- sqrt(unitarea*v$zh/pi); s <- sqrt(unitarea*v$en/pi)
    lens <- function(sep){
      ang <- function(z)acos(max(-1,min(1,z)))
      r*r*ang((sep^2+r^2-s^2)/(2*sep*r))+s*s*ang((sep^2+s^2-r^2)/(2*sep*s))-
        .5*sqrt(max(0,(-sep+r+s)*(sep+r-s)*(sep-r+s)*(sep+r+s)))
    }
    sep <- uniroot(function(z)lens(z)-unitarea*n[2],c(abs(r-s),r+s),tol=1e-10)$root
    stopifnot(abs(lens(sep)/unitarea-n[2])<1e-6)
    cx <- c(18.22,56.2)[j];cy <- 38.3
    xl <- cx-(sep+r+s)/2+r; xr <- xl+sep
    txt(cx,18.0,sprintf("%s (n = %d)",c("Corrections","New errors")[j],sum(n)),7.58,ink,TRUE)
    circ(xl,cy,r,"#D0E8EB")
    circ(xr,cy,s,"#F7DCDC")
    a <- acos((sep^2+r^2-s^2)/(2*sep*r));b <- acos((sep^2+s^2-r^2)/(2*sep*s))
    q1 <- seq(-a,a,length.out=220); q2 <- seq(pi-b,pi+b,length.out=220)
    poly(c(xl+r*cos(q1),xr+s*cos(q2)),c(cy+r*sin(q1),cy+s*sin(q2)),bothInk)
    circ(xl,cy,r,NA,cn,1.06);circ(xr,cy,s,NA,en,1.06)
    cts <- c((xl-r+xr-s)/2,(xr-s+xl+r)/2,(xl+r+xr+s)/2)
    txt(cts[1],cy,n[1],if(j==1)7.05 else 9.2,cn,TRUE)
    txt(cts[3],cy,n[3],if(j==1)8.55 else 9.2,en,TRUE)
    if(j==1)txt(cts[2],cy,n[2],11.3,"white",TRUE) else {
      seg(cts[2],cy,cts[2],cy-10.3,ink,.88)
      circ(cts[2],cy,.54,ink,"white",.37)
      txt(cts[2],cy-12.7,n[2],9.65,bothInk,TRUE)
    }
    txt(cx,58.65,sprintf("Both   %.2f%%",100*n[2]/sum(n)),8,bothInk,TRUE)
   }
  # Outlines identify the full sets. The filled lens marks their intersection.
    keyY <- 65.8
    circ(1.55,keyY,1.34,NA,cn,1.18)
    txt(4.24,keyY,"Chinese instructions",7.18,ink,FALSE,"left")
    L <- 33.75
    R <- 35.00
    radius <- 1.34
    theta <- acos((R-L)/(2*radius))
    arc <- seq(-theta,theta,length.out=70)
    poly(c(L+radius*cos(arc),R-radius*cos(arc)),
         c(keyY+radius*sin(arc),keyY-radius*sin(arc)),bothInk)
    circ(L,keyY,radius,NA,cn,.80)
    circ(R,keyY,radius,NA,en,.80)
    txt(37.62,keyY,"Both",7.18,ink,FALSE,"left")
    circ(49.45,keyY,1.34,NA,en,1.18)
    txt(52.14,keyY,"English instructions",7.18,ink,FALSE,"left")
  }

  # ---- 面板 e：各模型的纠错率、新增错误率及配对检验 ----
  panel_e <- function() {
    h <- helpers(OX["e"],OY["e"])
    txt <- h$txt; seg <- h$seg; box <- h$box; X <- h$X; Y <- h$Y
    headp <- function(letter,title,x=0,y=4){
      txt(x,y,letter,12.8,ink,TRUE,"left");txt(x+6.2,y,title,9.25,ink,TRUE,"left")
    }
    headp("e","Rates by instruction language")
    txt(102,4,"Paired McNemar tests",7.95,subink,FALSE,"right")
    for(i in 1:2){
      x <- c(.1,35.1)[i]
      box(x,10.45,3.65,2.4,c(cn,en)[i])
      txt(x+5,11.65,c("Chinese instructions","English instructions")[i],7.25,ink,FALSE,"left")
    }
    txt(74.1,12.3,"*",11.9,ink,TRUE)
    txt(76.5,11.65,"BH-adjusted P < 0.05",7.05,ink,FALSE,"left")
    x0 <- 5.3; x1 <- 101.6
    step <- (x1-x0)/10
    xm <- x0+(seq_along(mid)-.5)*step
    narrow <- if(any(systemfonts::system_fonts()$family=="Arial Narrow"))"Arial Narrow" else family
    for(j in 1:2){
      z <- if(j==1L) C else E
      hh <- c(17.65,38.5)[j]
      y0 <- c(34.40,55.1)[j]
      top <- c(20.05,42.80)[j]
      high <- c(70,10)[j]
      ticks <- if(j==1)c(0,20,40,60) else c(0,5,10)
      yy <- function(v)y0-(y0-top)*v/high
      txt(.1,hh,c("Correction rate (%)","New error rate (%)")[j],7.95,ink,TRUE,"left")
      txt(101.9,hh,sprintf("Significant in %d of 10 models",sum(z$p_BH20<.05)),7.0,subink,FALSE,"right")
      for(t in ticks){
        seg(x0,yy(t),x1,yy(t),if(t==0)graph else rule,if(t==0).8 else .59)
        txt(x0-1.45,yy(t),t,7.02,subink,FALSE,"right")
      }
      for(i in seq_along(mid)){
        x <- xm[i]
        value <- c(z$zh_pct[i],z$en_pct[i])
        stopifnot(all(value>=0),all(value<high))
        for(k in 1:2){
          u <- x+c(-1.54,1.54)[k]
          if(value[k]>0)box(u-1.31,yy(value[k]),2.62,y0-yy(value[k]),c(cn,en)[k]) else
            txt(u,y0-1.34,"0",6.95,c(cn,en)[k],TRUE)
        }
        if(z$p_BH20[i]<.05){
          y <- min(yy(max(value))-1.36,y0-3.76)
          seg(x-1.85,y,x+1.85,y,ink,.80)
          for(dx in c(-1.85,1.85))seg(x+dx,y,x+dx,y+.82,ink,.8)
          txt(x,y-1.02,"*",10.55,ink,TRUE)
        }
        if(j==2){
          # Both charts share the same x-axis and model order.
          lab <- list(c("ChatGPT-","6.3-Astra"), c("Claude-","Opus-5.5"), c("Claude-","Sonnet-5.5"),
            c("Claude-","Haiku-5.5"),c("ChatGPT-","6.2-Astra"),c("GLM-5.4"),c("Kimi-K-","3.1-Pro"),
            c("ChatGPT-","6-Astra"), c("DeepSeek-","V4-Pro"),c("Qwen4-","Max"))[[i]]
          stopifnot(gsub(" ","",paste(lab,collapse=""))==gsub(" ","",models[i]))
          box(x-3.66,56.18,7.32,.68,modelCols[i])
          txt(x,58.85,mid[i],7.2,ink,TRUE)
          for(k in seq_along(lab)){
            label.width <- convertWidth(grobWidth(textGrob(lab[k],gp=gpar(fontfamily=narrow,fontsize=6.85))),"mm",valueOnly=TRUE)
            size <- min(6.85,6.85*(step-.82)/label.width)
            grid.text(lab[k],X(x),Y(62.3+(k-1)*3.14),
                      gp=gpar(fontfamily=narrow,fontsize=size,col=ink))
          }
        }
      }
    }
  }

  draw <- function() {
    grid.newpage()
    grid.text("Figure 3", mm(W/2), mm(4.75),
              gp=gpar(fontfamily=font, fontsize=9.4, fontface="bold", col=ink))
    for (y in c(65.9, 159.45)) {
      grid.segments(mm(4), mm(H-y), mm(W-4), mm(H-y),
                    gp=gpar(col=rule, lwd=.96, lineend="butt"))
    }
    panel_a()
    panel_b()
    panel_c()
    panel_d()
    panel_e()
  }
  write_panel <- function(ext) {
    file <- file.path(out, paste0("Figure_3.", ext))
    if (ext == "pdf") {
      if (use_quartz) {
        quartz(type = "pdf", file = file, family = family, width = W/25.4, height = H/25.4, bg="white")
      } else {
        cairo_pdf(file = file, family = family, width = W/25.4, height = H/25.4, bg="white")
      }
    } else {
      ragg::agg_tiff(file, width = W, height = H, units = "mm", res = 600,
                     background = "white", compression = "lzw")
    }
    on.exit(invisible(dev.off()), add = TRUE)
    draw()
  }
  write_panel("pdf")
  write_panel("tiff")
  message("Wrote Figure_3.pdf and .tiff")
}
