library(dplyr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(irr)
library (lme4) #linear models, needed for ICC as well
library(stringr)
library(data.table) # to use fread() function for reading CSV files

# 287 SSc patients ILD_number and ct_scan_date data
list_of_ct_scans_of_all_287_SSc_patients <- read.csv ("//ad.hli.ubc.ca/Hackett/Hackett-Lab/Omid/Daniel Data/ILD_number and CT_scan_date of all 287 SSc patients in the 'SSc-ILD - All' folder .csv")
class(list_of_ct_scans_of_all_287_SSc_patients$CT_scan_date )
list_of_ct_scans_of_all_287_SSc_patients$CT_scan_date <- as.Date (as.character(list_of_ct_scans_of_all_287_SSc_patients$CT_scan_date), format = "%Y%m%d")


# CARE and treatment data
chart_review_data <- read.csv ("//ad.hli.ubc.ca/Hackett/Hackett-Lab/Omid/Daniel Data/CARE-PF Treatment Chart Review 2022_12_10.csv")
# convert the type of columns which contain dates to DATE type
chart_review_data$azastartdate <- as.Date(chart_review_data$azastartdate, format = "%d%b%Y")
chart_review_data$prednisone_date <- as.Date (chart_review_data$prednisone_date, format = "%Y-%m-%d")
chart_review_data <- chart_review_data %>% mutate(across(contains("startdate"), ~ as.Date(., format = "%Y-%m-%d")))
chart_review_data <- chart_review_data %>% mutate(across(contains("stopdate"), ~ as.Date(., format = "%Y-%m-%d")))
chart_review_data[chart_review_data == ""] <- NA






#### STEP 1
#Start to find the first_drug and the first_drug_date that has been used by patient 
data1 <- chart_review_data %>%
  select(ildnumber, 
         prednisone_date,
         mmfstartdate,
         azastartdate,
         cyclophosstartdate,
         rituxstartdate,
         csastartdate,
         tacstartdate,
         tocistartdate,
         mtxstartdate,
         ninstartdate,
         pirstartdate,
  )


data1_long <- pivot_longer(data1,
  cols = c(prednisone_date, mmfstartdate, azastartdate, cyclophosstartdate, rituxstartdate, csastartdate, tacstartdate, tocistartdate, mtxstartdate, ninstartdate, pirstartdate),
  names_to = "drug",
  values_to = "drug_date",
  
  )

data2 <- data1_long %>% 
  group_by(ildnumber) %>%
  slice_min(order_by = drug_date, n = 1, with_ties = FALSE) %>%
  rename(first_drug = drug, first_drug_date = drug_date)

data2$first_drug[is.na(data2$first_drug_date)] <- NA
#/ complete finding first_drug and first_drug_date for each ILD_number ---> the data is stored in "data2" variable
###/ STEP 1 FINISHED







### STEP 2
# Start to find the earliest_Ct_scan date and line_color(showing if the patient had any treatment before their first ct scan or not) 
data3 <- chart_review_data %>%
  select(ildnumber, 
         prednisone_date,
         mmfstartdate,
         azastartdate,
         cyclophosstartdate,
         rituxstartdate,
         csastartdate,
         tacstartdate,
         tocistartdate,
         mtxstartdate,
         ninstartdate,
         pirstartdate,
  )


#creating a dataset containing ILD_numbers and CT_scan_dates and details of drugs start and stop date for each ILD_number
merged_data1 <- list_of_ct_scans_of_all_287_SSc_patients %>%
  left_join(data3, by = c("ILD_number" = "ildnumber"))

# Determine earliest CT scan per ILD_number
# Determine line color: yellow if any treatment is before first CT scan
data4 <- merged_data1 %>%
  group_by(ILD_number) %>%
  summarise(
    earliest_CT = min(CT_scan_date, na.rm = TRUE),
    any_pre_treatment = any(
      (!is.na(prednisone_date) & prednisone_date < earliest_CT) |
        (!is.na(mmfstartdate) & mmfstartdate < earliest_CT) |
        (!is.na(azastartdate) & azastartdate < earliest_CT) |
        (!is.na(cyclophosstartdate) & cyclophosstartdate < earliest_CT) |
        (!is.na(rituxstartdate) & rituxstartdate < earliest_CT) |
        (!is.na(csastartdate) & csastartdate < earliest_CT) |
        (!is.na(tacstartdate) & tacstartdate < earliest_CT) |
        (!is.na(tocistartdate) & tocistartdate < earliest_CT) |
        (!is.na(mtxstartdate) & mtxstartdate < earliest_CT) |
        (!is.na(ninstartdate) & ninstartdate < earliest_CT) |
        (!is.na(pirstartdate) & pirstartdate < earliest_CT) 
    ),
    line_color = ifelse(is.na(any_pre_treatment), "black",
                        ifelse(any_pre_treatment, "orange", "black"))
  ) %>%
  select(ILD_number, earliest_CT, line_color)
#/ complete finding earliest_CT date and line_color for each ILD_number among 287 patients  ---> the data is stored in "data4" variable
####/ STEP 2 FINISHED






### STEP 3
# filteriing chart_review_data for only 287 SSc patients 
# &
# update the dataframe by adding data2 and data4 columns to it and also add number_of_ct_scans for each ILD_number
updated_chart_review_data_for_287_SSc_patients <- list_of_ct_scans_of_all_287_SSc_patients %>%
  group_by(ILD_number) %>%
  summarise( number_of_ct_scans = n()) %>%
  left_join(chart_review_data, by = c("ILD_number" = "ildnumber")) %>%
  left_join(data2, by = c("ILD_number" = "ildnumber")) %>%
  left_join(data4, by = c("ILD_number" = "ILD_number"))
#### STEP 3 FINISHED





### STEP 4
# removing the patients who have the stop date of a specific drug but does not have the start date of that drug
# &
# removing the patients who have only 1 CT scan
data5 <- updated_chart_review_data_for_287_SSc_patients %>%
  mutate(
    has_stopdate_but_has_not_startdate_for_mmf = ifelse(is.na(mmfstartdate) & !is.na(mmfstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_aza = ifelse(is.na(azastartdate) & !is.na(azastopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_cyclophos = ifelse(is.na(cyclophosstartdate) & !is.na(cyclophosstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_ritux = ifelse(is.na(rituxstartdate) & !is.na(rituxstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_csa = ifelse(is.na(csastartdate) & !is.na(csastopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_tac = ifelse(is.na(tacstartdate) & !is.na(tacstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_toci = ifelse(is.na(tocistartdate) & !is.na(tocistopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_mtx = ifelse(is.na(mtxstartdate) & !is.na(mtxstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_nin = ifelse(is.na(ninstartdate) & !is.na(ninstopdate), 1, 0),
    has_stopdate_but_has_not_startdate_for_pir = ifelse(is.na(pirstartdate) & !is.na(pirstopdate), 1, 0)
  ) %>%
  filter(
    has_stopdate_but_has_not_startdate_for_mmf == 0,
    has_stopdate_but_has_not_startdate_for_aza == 0,
    has_stopdate_but_has_not_startdate_for_cyclophos == 0,
    has_stopdate_but_has_not_startdate_for_ritux == 0,
    has_stopdate_but_has_not_startdate_for_csa == 0,
    has_stopdate_but_has_not_startdate_for_tac == 0,
    has_stopdate_but_has_not_startdate_for_toci == 0,
    has_stopdate_but_has_not_startdate_for_mtx == 0,
    has_stopdate_but_has_not_startdate_for_nin == 0,
    has_stopdate_but_has_not_startdate_for_pir == 0,
    number_of_ct_scans > 1
  )
###/ STEP 4 FINISHED 







### STEP 5
# selecting only the patients who were treatment naive before their first ct scan among 287 patients
# &
# selecting only the patients who their first_drug were AZA or MMFamong 287 patients
data6 <- data5 %>%
  filter(first_drug == "mmfstartdate" | first_drug == "azastartdate") %>%
  filter(line_color == "black") %>%
  select(
    ILD_number,
    first_drug,
    first_drug_date,
    line_color
  )
###/ STEP 5 FINISHED 
glimpse(data6)



### STEP 6
# finding CT1 : Start to find the closest ct scan prior using AZA or MMF drugs 
merged_data2 <- data6 %>%
  left_join(list_of_ct_scans_of_all_287_SSc_patients, by = c("ILD_number" = "ILD_number")) %>%
  mutate(difference_between_treatmentDate_and_CtScanDate = as.numeric(first_drug_date - CT_scan_date)) %>%
  filter(difference_between_treatmentDate_and_CtScanDate > 0) %>%
  group_by(ILD_number) %>%
  slice_min(order_by = difference_between_treatmentDate_and_CtScanDate, n = 1, with_ties = FALSE) %>%
  rename(
    date_of_CT1 = CT_scan_date,
    difference_between_treatmentDate_and_CT1 = difference_between_treatmentDate_and_CtScanDate
  ) %>%
  select(
    ILD_number,
    first_drug,
    first_drug_date,
    date_of_CT1,
    difference_between_treatmentDate_and_CT1
  )
###/ STEP 6 FINISHED






### STEP 7
# finding CT2 : Start to find the closest ct scan after using AZA or MMF drugs (there should be at leat 3 month window between the treatment and the CT scan after that) 
merged_data3 <- data6 %>%
  left_join(list_of_ct_scans_of_all_287_SSc_patients, by = c("ILD_number" = "ILD_number")) %>%
  mutate(difference_between_treatmentDate_and_CtScanDate = as.numeric(CT_scan_date - first_drug_date)) %>%
  filter(difference_between_treatmentDate_and_CtScanDate > 90) %>%
  group_by(ILD_number) %>%
  slice_min(order_by = difference_between_treatmentDate_and_CtScanDate, n = 1, with_ties = FALSE) %>%
  rename(
    date_of_CT2 = CT_scan_date,
    difference_between_treatmentDate_and_CT2 = difference_between_treatmentDate_and_CtScanDate
  ) %>%
  select(
    ILD_number,
    first_drug,
    first_drug_date,
    date_of_CT2,
    difference_between_treatmentDate_and_CT2
  )
###/ STEP 7 FINISHED






### STEP 8
# Chech if there have been any drug usage between treatment_date(for patients using aza or mmf and had no pretreatment) and CT2

data7 <- data5 %>%
  filter(first_drug == "mmfstartdate" | first_drug == "azastartdate") %>%
  filter(line_color == "black") %>%
  select(
    ILD_number,
    prednisone_date,
    mmfstartdate,
    azastartdate,
    cyclophosstartdate,
    rituxstartdate,
    csastartdate,
    tacstartdate,
    tocistartdate,
    mtxstartdate,
    ninstartdate,
    pirstartdate,
  )

merged_data4 <- merged_data3 %>%
  select(ILD_number, first_drug_date, date_of_CT2, difference_between_treatmentDate_and_CT2) %>%
  left_join(data7, by = c("ILD_number" = "ILD_number")) %>%
  mutate(
    if_patient_has_used_any_drug_between_treatment_and_CT2 = any(
      (!is.na(prednisone_date) & prednisone_date > first_drug_date & prednisone_date < date_of_CT2),
      (!is.na(mmfstartdate) & mmfstartdate > first_drug_date & mmfstartdate < date_of_CT2),
      (!is.na(azastartdate) & azastartdate > first_drug_date & azastartdate < date_of_CT2),
      (!is.na(cyclophosstartdate) & cyclophosstartdate > first_drug_date & cyclophosstartdate < date_of_CT2),
      (!is.na(rituxstartdate) & rituxstartdate > first_drug_date & rituxstartdate < date_of_CT2),
      (!is.na(csastartdate) & csastartdate > first_drug_date & csastartdate < date_of_CT2),
      (!is.na(tacstartdate) & tacstartdate > first_drug_date & tacstartdate < date_of_CT2),
      (!is.na(tocistartdate) & tocistartdate > first_drug_date & tocistartdate < date_of_CT2),
      (!is.na(mtxstartdate) & mtxstartdate > first_drug_date & mtxstartdate < date_of_CT2),
      (!is.na(ninstartdate) & ninstartdate > first_drug_date & ninstartdate < date_of_CT2),
      (!is.na(pirstartdate) & pirstartdate > first_drug_date & pirstartdate < date_of_CT2)
    )
  )

###/ STEP 8 FINISHED






### STEP 9
# creating the final cohort containing all the patients who have used MMF or AZA as their first tretment and they wre treatment naive before baseline and they have not used any drug between the treatment and the CT2
final_cohort <- merged_data4 %>% 
  filter(if_patient_has_used_any_drug_between_treatment_and_CT2 == FALSE) %>%
  select(ILD_number, date_of_CT2, difference_between_treatmentDate_and_CT2) %>%
  left_join(merged_data2, by = c("ILD_number" = "ILD_number")) %>%
  select(
    ILD_number,
    first_drug,
    first_drug_date,
    date_of_CT1,
    date_of_CT2,
    difference_between_treatmentDate_and_CT1,
    difference_between_treatmentDate_and_CT2
  )
###/ STEP 9 FINISHED

#write.csv(final_cohort, "//ad.hli.ubc.ca/Hackett/Hackett-Lab/Omid/Texture Analysis/ILD_number and date of 2 ct scans for patients who have CT-MMF-CT or CT-AZA-CT among all 287 SSc patients.csv", row.names = FALSE)







### STEP 10
# Plotting he timeline for the selected patients
merged_data5 <- final_cohort %>%
  left_join(merged_data4, by = c("ILD_number" = "ILD_number")) %>%
  left_join(data4, by = c("ILD_number" = "ILD_number")) %>%
  left_join(list_of_ct_scans_of_all_287_SSc_patients, by = c("ILD_number" = "ILD_number")) %>%
  mutate(ILD_factor = factor(ILD_number))


p <- ggplot(merged_data5, aes(x = CT_scan_date, y = ILD_factor, group = ILD_factor)) +
  geom_line(aes(color = line_color), size = 1) +
  scale_color_identity()

#Add treatment points
p <- p +
  geom_point(data = merged_data5, aes(x = CT_scan_date, y = ILD_factor, color = line_color),shape = 16, size = 3) +
  geom_point(data = merged_data5, aes(x = prednisone_date, y = ILD_factor), color = "red", shape = 16, size =2 ) +
  geom_point(data = merged_data5, aes(x = mmfstartdate, y = ILD_factor), color = "green", shape = 16, size = 2) +
  geom_point(data = merged_data5, aes(x = azastartdate, y = ILD_factor), color = "blue1", shape = 16, size = 2) +
  geom_point(data = merged_data5, aes(x = cyclophosstartdate, y = ILD_factor), color = "purple", shape = 16, size = 2) +
  geom_point(data = merged_data5, aes(x = rituxstartdate, y = ILD_factor), color = "violet", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = csastartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = tacstartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = tocistartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = mtxstartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = ninstartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)+
  geom_point(data = merged_data5, aes(x = pirstartdate, y = ILD_factor), color = "brown", shape = 16, size = 2)


#Beautify
p + labs(title = "CT Scan Timeline with Treatments", x = "Date", y = "ILD Number") +
  scale_x_date(limits = as.Date(c("2005-01-01", "2025-01-01"))) +
  theme_minimal()
###/ STEP 10 FINISHED









### STEP 11
# creating a histogram for the time between pre scan (CT1) and treatment
# &
# creating a histogram for the time between treatment and post scan (CT2)
p1 <- ggplot(final_cohort, aes(x = difference_between_treatmentDate_and_CT1)) +
  geom_histogram(binwidth = 100, fill = "steelblue", color = "black") +
  scale_x_continuous(breaks = c(0, 100,200,300,400,500,600,700,800,900,1000,1100,1200,1300,1400,1500)) +
  labs(title = "Histogram of days between pre scan (CT1) and treatment ",
       x = "Days",
       y = "Frequency") +
  geom_text(aes(label = paste("Median:", median(difference_between_treatmentDate_and_CT1), "\n IQR:", IQR(difference_between_treatmentDate_and_CT1))), x = 1000, y = 10, , color = "red", size = 6)

p2 <- ggplot(final_cohort, aes(x = difference_between_treatmentDate_and_CT2)) +
  geom_histogram(binwidth = 100, fill = "steelblue", color = "black") +
  scale_x_continuous(breaks = c(100,200,300,400,500,600,700,800,900,1000,1100,1200,1300)) +
  labs(title = "Histogram of days between post scan (CT2) and treatment ",
       x = "Days",
       y = "Frequency")+
  annotate("text", x = 3, y = 3, label = "Hello, ggplot!")

###/ STEP 11 FINISHED





### STEP 12
# finding the age, sex, and smoking history of the patients
information_of_patients <- read.csv("//ad.hli.ubc.ca/Hackett/Hackett-Lab/Omid/Daniel Data/CARE-PF Export 2024_12_06 (FINAL) - Patients.csv")
class(information_of_patients$dob)

information_of_patients$dob <- as.Date(information_of_patients$dob, format = "%Y-%m-%d")

data8 <- information_of_patients %>%
  select(ild_number, dob, smoked, current_smoker, male, diagnosis)
data8$current_smoker[is.na(data8$current_smoker)] <- 0 

merged_data6 <- final_cohort %>%
  left_join(data8, by = c("ILD_number" = "ild_number")) %>%
  mutate(age = floor(as.numeric(Sys.Date() - dob)/365)) %>%
  ungroup()


data9 <- merged_data6 %>%
  summarise(
    mean_age = mean(age, na.rm = TRUE),
    std_age = sd(age, na.rm = TRUE),
    number_of_females = sum(male == 0),
    percentage_of_females = sum(male == 0) / n() * 100,
    number_of_smoked = sum(smoked == 1),
    percentage_of_smoked = sum(smoked == 1) / n() * 100,
    number_of_current_smoker = sum(current_smoker == 1),
    percentage_of_current_smoker = sum(current_smoker == 1) / n() * 100,
    median_of_dffrence_between_preScan_and_treatment_in_days = median(difference_between_treatmentDate_and_CT1),
    median_of_dffrence_between_postScan_and_treatment_in_days = median(difference_between_treatmentDate_and_CT2),
    IQR_of_diffrence_between_preScan_and_treatment_in_days = IQR(difference_between_treatmentDate_and_CT1),
    IQR_of_diffrence_between_postScan_and_treatment_in_days = IQR(difference_between_treatmentDate_and_CT2),    
  )

###/ STEP 12 FINISHED
