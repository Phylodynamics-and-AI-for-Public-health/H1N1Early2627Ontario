#! /usr/bin/awk -f
#
#
BEGIN{
	FS = "\t"; OFS = "\t"; sample = burnin
}

/^Sample/{next}

# This here is the main section reading in the BDMM results
{
	
	
	if($1 >= burnin){
	#print burnin,$1 > "/dev/stderr"

		if($1 == sample){ # If we're in the same section, we need to load in the results

			if($5 ~ /$^/){
				next
			}else if($5 ~ /NA/){
				ind = $4
			}else if($6 ~ /NA/){
				ind = $4":"$5
			}else{
				ind = $4":"$5":"$6
			}

			# First time pulling out the columns. Want to sort them appropriately
			if(sample == burnin){ # Want to sort the columns appropriately

				if(!(ind in colNames)){
					colNames[ind] = ind
					#asort(colNames)
				}
				asort(colNames, sortedColNames)
				#for(key in sortedColNames) print key,sortedColNames[key]
			}

			age[$3][ind] = age[$3][ind] + $7
			
		}else{ # If we no longer match, need to print the results
			if(sample == burnin){ # First time we're printing
					printf "Sample\tAge"
					for(key in sortedColNames){
						printf "\t"sortedColNames[key]
					}
					printf "\n"
				}

			for(key in age){ # Going over the age
				printf sample"\t"key
	
				for(key2 in sortedColNames){ # Now the variables
					printf "\t"age[key][sortedColNames[key2]]
				}
	
				printf "\n"
			}	
	
			# Now to reset the analysis
			delete age
	
			sample = $1
	
			if($4 != "O"){ # If we're in the same section, we need to load in the results
				if($5 ~ /NA/){
					ind = $4
				}else if($6 ~ /NA/){
					ind = $4":"$5

				}else{
					ind = $4":"$5":"$6

				}

				age[$3][ind] = age[$3][ind] 
			}
		}
	}
}

END{ # Making sure we get the final run of data out
	for(key in age){ # Going over the age
		printf sample"\t"key
	
		for(key2 in sortedColNames){ # Now the variables
			printf "\t"age[key][sortedColNames[key2]]
		}
	
		printf "\n"
	}	
}
