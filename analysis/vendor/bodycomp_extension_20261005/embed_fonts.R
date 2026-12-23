# R/GS font embedding only. No statistical or layout changes.
for(p in list.files('figures',pattern='\\.pdf$',full.names=TRUE)){if(grepl('collision',p))next;grDevices::embedFonts(p,outfile=paste0(p,'.embedded.pdf'));stopifnot(file.exists(paste0(p,'.embedded.pdf')));file.copy(paste0(p,'.embedded.pdf'),p,overwrite=TRUE);unlink(paste0(p,'.embedded.pdf'))}
