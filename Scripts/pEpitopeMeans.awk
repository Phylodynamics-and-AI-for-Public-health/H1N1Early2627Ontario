#! /usr/bin/awk -f
#

# We're using Welfords method to calculate the variance here. What's missing at the
# end here is that we need to divide s by n - 1. That'll need to be done outside of the
# function
# Note: broken as it's not quite calculating the same values as R var(). var(1:5) = 2.5, I'm getting 1.25!
# m = mean
# s = sum of squared deviations
function welford_update(state, x,     delta,     delta2){
	
	state["n"]++ # updating the count

	delta = x - state["m"] # Calculating the first delta
	state["m"] += m + delta / state["n"] # Calculatng the updated mean
	delta2 = x - state["m"] # Calculating the second delta, notice the updated mean is used here

	state["s"] += delta * delta2
	
	#return(funArray)
}

# Quick way to calculate the maximum value between two variables
function maxVal(     a,      b){
	if(      a >      b){
		return(      a)
	}else{
		return(      b)
	}
}

# We're calculating the standard error the mean here
# Note: this assumes normality and that you want a 95%CI
function SE(sd, len){
	Error=1.96 * sd/sqrt(len) # Looking for a 95% CI
	return(Error)
}

BEGIN{
	fn = 0
}

# This is loading all the data into memory
{
	if(FNR == 1){ # if this is the first entry of a file
		print "Now looking at: " FILENAME > "/dev/stderr"

		fn++
		lengthAA = length($2)

		if(lengthAA == 0){
			printf "The AA strings for " FILENAME " is empty!\n" > "/dev/stderr"
			err = 1
			exit 1
		}

		split(FILENAME, a, /_|\./)
		lengthSite = a[2]

		# Delete the arrays if they already exist
		if(fn > 1){
			delete sample
			delete AA
		}
		
		# Now we load in the data
		sample[FNR] = $1
		AA[FNR] = $2

		next
	}

	# Now we load in the data
	sample[FNR] = $1
	AA[FNR] = $2

	for(i = 1; i < FNR; i++){ # Don't want to do a self comparison at the end
		dist = 0 # Distance starts at 0
		
		if(i == 1 && length(AA[i]) != length(AA[FNR])){
				printf "Strings aren't the same length for " i " and " FNR "!" > "/dev/stderr"
				err = 1
				exit 1
			}

		for(s = 1; s <= lengthAA; s++){
			if(substr(AA[i],s,1) != substr(AA[FNR],s,1)) dist++
		}

		sumVal = (dist/a[2]) # This distance

		# This here will allow us to calculate the variance correctly
		if(fn == 1){ # Some setup if it's the first time
			finalArray[sample[i]][sample[FNR]]["m"] = sumVal
			finalArray[sample[i]][sample[FNR]]["s"] = 0
			finalArray[sample[i]][sample[FNR]]["n"] = 1
			finalArray[sample[i]][sample[FNR]]["max"] = sumVal
			next
		}
			
		# Calculating the mean
		welford_update(finalArray[sample[i]][sample[FNR]], sumVal)

		# Updating the maximum value
		finalArray[sample[i]][sample[FNR]]["max"] = maxVal(finalArray[sample[i]][sample[FNR]]["max"], sumVal)
	}
	
}

# Now we need to actual parse through the list and output the mean distances

END{
	if (err) exit 1	

	print "Now printing the pEpitope Averages of " fn " sites" > "/dev/stderr"
	for(key in finalArray){
		for(key2 in finalArray[key]){
			sd = sqrt(finalArray[key][key2]["s"]/(finalArray[key][key2]["n"] - 1))
			mean=finalArray[key][key2]["m"]
			Error=SE(sd,finalArray[key][key2]["n"])
			max = finalArray[key][key2]["max"]

			#print key, key2, mean, var
			print key, key2, mean - Error, mean, mean + Error, max
			}
		}
}
