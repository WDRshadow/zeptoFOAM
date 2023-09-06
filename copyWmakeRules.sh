#!/bin/bash

# Get target distribution directory from argumets
targetDistDir=$1

# Check if a target distribution directory was provided
if [[ -z "${targetDistDir}" ]]; then :
	echo "ERROR: no target distribution directory provided."
	exit 1
fi

# Check if it is a valid directory
if [[ ! -d "${targetDistDir}" ]]; then :
	echo "ERROR: directory \"${targetDistDir}\" not found."
	exit 1
fi

# Check if the target distribution directory contains a wmake subdirectory
if [[ ! -d "${targetDistDir}/wmake" ]]; then :
	echo "ERROR: directory \"${targetDistDir}\" does not contain a "wmake" subdirectory."
	exit 1
fi

# Check if the target distribution directory wmake subdirectory contains a rules subdirectory
if [[ ! -d "${targetDistDir}/wmake/rules" ]]; then :
	echo "ERROR: directory \"${targetDistDir}/wmake\" does not contain a "rules" subdirectory."
	exit 1
fi

# Define target directory
rulesDir="${targetDistDir}/wmake/rules/"

# Copy rules into target directory
cp -rv wmake/rules/* ${rulesDir}
echo "run \"source ${targetDistDir}/etc/bashrc\" for the changes to take effect"
