# -*- coding: utf-8 -*-
"""
Created on Wed Oct  5 13:29:53 2022

@author: Philipp
"""

import csv






def only_one_unique_element_in_list(l):
    """ True if all elements of the (non-empty) list are equal """
    return len(set(l)) == 1
    
    
    
def check_multiple_lists_are_identical(ll):
    if len(ll) == 0: return True
    h1 = []
    l1 = ll[0]
    for l2 in ll[1:]:
        h1.append(sorted(l1) == sorted(l2))
    return False if False in h1 else True


def calculate_overlap_coefficient(l1, l2):
    l1 = set(l1)
    l2 = set(l2)
    overlap = list(set(l1) & set(l2))
    minimal_length = len(l1) if len(l1) < len(l2) else len(l2)
    overlap_coefficient = len(overlap) / minimal_length
    return overlap_coefficient


def save_lists_in_csv(l, file_name):
    """ """
    with open(file_name, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerows(l)
        
        
# def save_dict_in_csv(d, file_name, field_names):
#     """ """
#     with open(file_name, "w", newline="") as f:
#         writer = csv.DictWriter(f, fieldnames = field_names)
#         writer.writeheader()
#         writer.writerows(d)