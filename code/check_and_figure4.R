# Added for distribution. Run locally after the pipeline, or use existing D1.
library(data.table)
library(ggplot2)
root <- Sys.getenv("MIMIC_DIR")
stopifnot(nzchar(root), dir.exists(root))
out <- file.path(root, "pmsa_jcmc")
fig <- file.path(out, "figure")
dir.create(fig, showWarnings = FALSE)
d <- fread(file.path(out, "D1_mimic.csv"))
stopifnot(nrow(d)>0, !anyNA(d$stay_id), all(d$pmsa_0>0))
ids <- list.files(root, pattern="^icustays[.]csv([.]gz)?$", full.names=TRUE,
                  recursive=TRUE, ignore.case=TRUE)
if (length(ids)!=1L) stop("Expected one icustays.csv or icustays.csv.gz under MIMIC_DIR.")
stream <- if (grepl("[.]gz$",ids,ignore.case=TRUE)) gzfile(ids,"rt") else file(ids,"rt")
icu <- tryCatch(read.csv(stream, colClasses="character"), finally=close(stream))
stopifnot(all(c("stay_id","subject_id") %in% names(icu)), !anyDuplicated(icu$stay_id))
patients <- icu$subject_id[match(as.character(d$stay_id),icu$stay_id)]
stopifnot(!anyNA(patients), all(nzchar(patients)))
k <- median(0.04*d$map_0+d$cc*d$co_0)
frac <- 0.96*d$cvp_0/d$pmsa_0
audit <- data.table(episodes=nrow(d), stays=uniqueN(d$stay_id), patients=uniqueN(patients),
                    median_k=k, threshold=k/0.96, median_fraction=median(frac),
                    q25=unname(quantile(frac,.25)),q75=unname(quantile(frac,.75)),
                    rho=cor(frac,d$cvp_0,method="spearman"))
print(audit)
fwrite(audit,file.path(out,"baseline_audit.csv"))
curve_data <- data.frame(x=seq(0,30,length.out=601))
curve_data$y <- 0.96*curve_data$x/(0.96*curve_data$x+k)
plot4 <- ggplot(data.frame(x=d$cvp_0,y=frac),aes(x,y)) +
  geom_hline(yintercept=.5,colour="grey70",linewidth=.3) +
  geom_point(alpha=.45,size=1.6) + geom_line(data=curve_data,linewidth=.7) +
  scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.25)) +
  labs(x="Baseline CVP (mm Hg)",y="Atrial term as a fraction of Pmsa") +
  theme_classic(base_size=11) + theme(axis.text=element_text(colour="black"))
ggsave(file.path(fig,"figure4.png"), plot4, width=5,height=4,dpi=300)
ggsave(file.path(fig,"Fig4.pdf"), plot4, width=5,height=4,device=cairo_pdf)
if (audit$stays != audit$patients)
  stop("Repeated patients across ICU stays. Reconcile patient counts and clustering before release.")
