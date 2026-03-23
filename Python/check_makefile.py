#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Code to check if makefile includes all necesary header files & code to test for change of files compared to the last revision via checksums
"""
import re
import os
import sys
import hashlib

#################################################
#### check makefile for missing header files ####
#################################################

def check_headers_included(files_from_makefile):
    # get header files included in makefile
    included_headers = get_included_headers_makefile(files_from_makefile)
    
    # print("\n included files")
    # for i in files_from_makefile:
    #     print(i)
        
    # print("\nincluded headers")
    # for i in included_headers:
    #     print(i)  
    fname = "PreProOutput.txt" 
    found_headers = get_headers_from_preprocessor_file(fname)

    # print("\nfound headers ")
    # for i in found_headers:
    #     print(i)      
                  
    diff_headers = get_diff(set(found_headers), set(included_headers))
    
    #output
    header_check_output(diff_headers, 0)
    
    diff_headers = get_diff(set(included_headers), set(found_headers))
    
    #output
    header_check_output(diff_headers, 1)

    return 0

def get_headers_from_preprocessor_file(fname):
        # get used header files from preprocessor output
    found_headers = []
    #check if file is availiable
    try:
        file_content = open(file,'r') # read file
    except OSError:
        print('cannot find/open', fname) # if not found print
        pass
    else:
        # go through each line
        for line in file_content:
            words = line.split()
            
            if len(words)>0:
                line_string = line.lstrip()
                #split str in individual elements
                split_str = line_string.split()
                # go through all parts of each line
                for string_part in split_str:
                    # check if header file
                    if string_part.endswith('.h"') or string_part.endswith('.hpp"'):
                        # check if included header file is from Gadget and not the system
                        if "/../" in string_part:
                            header_fname = string_part.rsplit('/', 1)[-1][:-1]
                            found_headers.append(header_fname)
                            
        found_headers = list(dict.fromkeys(found_headers))
    return found_headers

def get_included_headers_makefile(file_list):
    # create empty list for flags
    found_headers = []
    # find .h or .hpp files
    for file in file_list:
        if file.endswith(".h") or file.endswith(".hpp"):
            # modify string
            header_string = re.sub(r'.*?/', '/', file)
            header_string = header_string.replace('/', '')
            # add to list
            found_headers.append(header_string)

    # remove duplicates
    found_headers = list(dict.fromkeys(found_headers))
    return found_headers

def header_check_output(diff_headers, switch):
    # check if there are missing headers
    if len(diff_headers) > 0:
        # print missing header files
        if switch == 0: print("\nWARNING: Makefile is incomplete. The following header files are not included:")
        if switch == 1: print("\nWARNING: Makefile is 'over'complete. The following header files are included but not needed:")
        for item in diff_headers:
            print("  ",item)
    else:
       if switch == 0: print("\nMakefile is including all necessary header files.")
       if switch == 1: print("\nMakefile is not including unnecessary header files.")
    return 0

def get_diff(used, availiable):
    ''' get diff between two sets '''
    # make diff between used and availiable flags
    diff = used.difference(availiable)
    return diff

##################################
#### check checksums of files ####
##################################

def create_md5sum(fname):
    ''' create md5sum checksums for a file '''
    hash_md5sum = hashlib.md5()
    # read in chunks of the file
    with open(fname, "rb") as file:
        for chunk in iter(lambda: file.read(4096), b""):
            hash_md5sum.update(chunk)
    # return hash
    return hash_md5sum.hexdigest()

def check_if_files_got_changed():
    ''' compare included files from makefile with hashes in saved checklist '''
    # get all c/cpp/h/hpp files in current directory
    fnames = get_all_files()

    # fnames = ["balance-head.txt","balance.txt","code-guidelines.txt","cpu-timestep.txt","cpu.txt"]#,"energy.txt","info.txt","paramchanges.txt","timebin.txt"]#,"timing.txt"]

    # get hashes and filenames from checklist.chk - filename is a placeholder from testing
    hash_list, filename_list = get_hash_from_savelist("checklist.chk")

    # get diff between file lists and print if there are files missing in the checklist file
    diff = get_diff(set(fnames), filename_list)
    diff_output(diff)
            
    # get list of modified files and print if there are some
    modified_files = get_list_modified_files(fnames, filename_list, hash_list)    
    
    return 0 

def get_hash_from_savelist(file):
    ''' Get two lists from the savefile containing the hashes and the filenames. '''
    hash_list = []
    filename_list = []
    
    try:
        file_content = open(file,'r') # read file
    except OSError:
        print('cannot find/open', file) # if not found print
        pass
    else:
        # read content of file and save hash vaues and filenames in lists
        for line in file_content:
            words = line.split()
            hash_list.append(words[0])
            filename_list.append(words[1])
            
    return hash_list, filename_list

def get_all_files():
    ''' Get all filenames+path from current directory '''
    #get current directory
    current_dir = os.path.abspath(os.getcwd())
    
    # get all files in current and subdirectories
    file_list = []
    for (dirpath, _, filenames) in os.walk(current_dir):
        for filename in filenames:
            # only select .c, .h, .hpp and .cpp files
            if filename.endswith('.c') or filename.endswith('.h') or filename.endswith('.hpp') or filename.endswith('.cpp'):
                file_list.extend([str(dirpath)+'/'+filename] )
    return file_list

def diff_output(diff):
    ''' print diff output '''
    if len(diff) > 0:
        print("The following files are not within the checklist file:")
        for i in diff:
            print("  "+str(i))
    return 0
    
def get_list_modified_files(fnames, filename_list, hash_list):
    ''' get modified files by comparing the hashes '''
    modified_files = []
    for f in fnames:
        # create hash for file
        hash = create_md5sum(f)
        # compare hash with saved hash for file
        if hash_list[filename_list.index(f)] != hash:
            modified_files.append(f)

    # print if there are modified files
    if len(modified_files) > 0:
        print("The following files are modified from their repo version:")
        for i in modified_files:
            print("  "+str(i))
            
    return modified_files

if __name__ == "__main__":
    # check for header files - to be run during compilation
    check_headers_included(sys.argv[2:])
    
# add these lines to the makefile to create the preporcessor file and run the test

# $(CC) $(OPTIMIZE) $(SOURCE_FILES) $(LIBS) $(RLIBS) > PreProOutput.txt
# @if python3 -c 'import sys; exit(0 if sys.version_info >= (3, 0) else 1)' 2>/dev/null; then \
# 		python3 check_makefile.py $(CONFIG) $(OBJS) $(INCL) $(PM_OBJS); \
# 	else \
# 		echo "Python3 is not available - trying Python2.7"; \
# 		if Python2.7 -c 'import sys; exit(0 if sys.version_info >= (2, 7) else 1)' 2>/dev/null; then \
# 			python2.7 check_makefile.py $(CONFIG) $(OBJS) $(INCL) $(PM_OBJS); \
# 		else \
# 			echo "Python2.7 is also not available"; exit 1; \
# 		fi; \
# 	fi

    # check checksums for all files - can be run anytime
    check_if_files_got_changed()
