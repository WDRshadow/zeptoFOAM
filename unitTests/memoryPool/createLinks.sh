#!/bin/bash

filesToLink=("../../core/memoryPool/cudaMemoryPool.C" \
             "../../core/memoryPool/cpuMemoryPool.C" )

for file in ${filesToLink[@]}; do :
	ln -srf ${file}
done

