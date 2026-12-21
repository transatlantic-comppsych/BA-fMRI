#combine eventfiles

directory_path <- "./eventfiles/"

# List all files in the directory
files <- list.files(directory_path)

combined_df <- data.frame()

# Loop through each file and perform an action
for (file in files) {

  # Full path to the file
  file_path <- file.path(directory_path, file)
  
  # Example: Read the file if it's a text file (optional action)
  if (grepl("\\.tsv$", file)) {
    df <- read.delim(file_path, header = TRUE, sep = "\t")
    parsed_filename <- replicate(dim(df)[1],strsplit(file, "_")[[1]])
    df2=cbind(df, t(parsed_filename))
    combined_df <- rbind(combined_df, df2)
  }
}

names(combined_df)[19:23]=c("SDAN","session","task","run","event")
combined_df$SDAN=gsub("sub-","",combined_df$SDAN)  # BIDS subject label -> SDAN
combined_df$session=gsub("ses-","",combined_df$session)

write.csv(combined_df,file="combinedEvents.csv",row.names = FALSE,col.names=FALSE)
