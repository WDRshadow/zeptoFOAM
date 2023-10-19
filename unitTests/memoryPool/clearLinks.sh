#!/bin/bash

filesToLink=("cudaMemoryPool.C" \
             "cpuMemoryPool.C" )

for file in ${filesToLink[@]}; do :
	rm -rf ${file}
done

