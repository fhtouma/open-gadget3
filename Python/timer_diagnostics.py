"""
This file contains a class to read and plot timer details from the timer files.
It is used to get deeper insights into the performance of the code. 

"""

import re
import os
import numpy as np
from os.path import expanduser
import matplotlib.pyplot as plt
home = expanduser("~")

class TimerDetailsPlottingClass:
    colormap_name = 'hsv'
    cmap = plt.get_cmap(colormap_name)
    
    folder_of_file = os.path.dirname(os.path.abspath(__file__))
    folder = original_string.rstrip("Python/")
    path_to_timer_detail_files = folder+'/timer_details/'
    prefix = 'cpu_timestep_'
    
    def __init__(self, step_range = []):
        file_list = [f for f in os.listdir(self.folder_path) if f.startswith(self.prefix)]
        file_list.sort(key = self.get_number)
        
        print("reading files: ")
        for file_name in file_list:
            print(file_name)
            
        self.timer_list_all_files, self.task_names, self.step_range = self.read_timer_from_files(file_list, step_range)
        self.N_Tasks  =len(self.timer_list_all_files)
        self.N_total_Steps = len(self.timer_list_all_files[0])
        
        if self.N_Tasks > 4:
            self.xdim = 4 
            self.ydim = int(self.N_Tasks/4)+1
        else:
            self.xdim = self.N_Tasks
            self.ydim = 1
    
    def read_timer_from_files(self, file_list, step_range = []):
        """ 
        function to read timer files and return a list of dictionaries
        with the step_range parameter the range of steps to be read can be defined
        otherwise it reads the first 100.000 steps
        """
        
        timer_list_all_files = []
        task_names = []

        # only read within range
        if step_range == []:
            step_range = [0, 100000]
            
        start_reading = False
        
        for filename in file_list:
            # Open and read the file
            with open(filename, 'r') as file:
                content = file.readlines()

            # Use regular expressions to find all occurrences of category names, their values, and spaces before "-"
            pattern = re.compile(r'(\s*)- ([A-Za-z_]+)\s+:\s+([0-9.]+)\s+sec')

            # Create lists to store the results
            result_list = []
            result_list_step = []

            # Create a stack to keep track of the current hierarchy
            stack = []
            len_task_names = len(task_names)
            
            # Iterate through each line in the file content
            for line in content:
                if line.startswith("This is Task:") and (len(task_names) == len_task_names):
                    task_names.append(line.split(":")[1].strip())

                # only read within range
                if line.startswith("Step "):
                    # get current step number
                    step_number = int(re.findall(r'\b\d+\b', str(line))[0])
                    if (step_number >= step_range[0]) and (step_number <= step_range[1]):
                        start_reading = True
                    else:
                        start_reading = False

                    # end loop when step number is larger than given range
                    if step_number > step_range[1]:
                        break
                    
                if start_reading:
                    # Stop reading when a line starts with "Step"
                    if line.startswith("Step "):
                        result_list.append(result_list_step)
                        result_list_step = []
                    
                    # Match the pattern in the current line
                    match = pattern.match(line)

                    if match:
                        # Extract information
                        spaces, category, value = match.groups()
                        level = int((len(spaces) - 4) / 2)

                        # Create a node for the current category
                        node = {"level": level, 'category': category, 'value': float(value), 'children': []}

                        # Adjust the stack to match the current level
                        while stack and stack[-1]['level'] >= level:
                            stack.pop()

                        # Add the current node to the parent's children
                        if stack:
                            stack[-1]['node']['children'].append(node)
                        else:
                            result_list_step.append(node)

                        # Update the stack
                        stack.append({'level': level, 'node': node})
    
            # adjust number of steps that have been read
            if step_number < step_range[1]:
                step_range[1] = step_number
            
            # Print the resulting hierarchical structure
            result_list = result_list[1:]
            timer_list_all_files.append(result_list)
        return timer_list_all_files, task_names, step_range

    def get_number(self, filename):
        """ helper function to sort files by number """
        return filename[-5]     

    def get_steps_for_plotting(self, steps_to_plot = []):
        # check if sub steps are defined and if they are within range
        if steps_to_plot == []:
            Active_Steps = np.arange(self.step_range[0],self.step_range[1],1)
            N_Steps = self.step_range[1] - self.step_range[0]
        else:
            if (self.step_range[0] <= steps_to_plot[0]) and (self.step_range[1] >= steps_to_plot[1]):
                Active_Steps = np.arange(steps_to_plot[0],steps_to_plot[1],1)
                N_Steps = steps_to_plot[1] - steps_to_plot[0]
            else:
                print("Provided range is not within the range of the data!")
                return 0, 0
        return Active_Steps, N_Steps
    
    def plot_main_level(self, steps_to_plot = []):
        """ 
        This function does two plots for the first level.
        In the first plot the times for each task as a fucntion of regions is plotted.
        In the second plot the times of a particular region is plotted as a function of tasks.
        In the input the Steps to be plotted can be defined. If not defined all steps are plotted.
        """
        # check if sub steps are defined and if they are within range
        Active_Steps, N_Steps = self.get_steps_for_plotting( steps_to_plot )

        # iterate over all steps defined in the function call
        for Step in range(N_Steps):
            # first plot for each task the regions
            plt.rc('font',family='serif')
            plt.rcParams.update({'font.size': 8})
            plt.figure(figsize=(self.xdim*5,self.ydim*5))
            plt.suptitle(' Step ' + str(Active_Steps[Step]), fontsize = 14)

            # iterate over all tasks
            for Task in range(self.N_Tasks):   
                result_list = self.timer_list_all_files[Task]
                level_0_nodes = [node for node in result_list[Step] if node['level'] == 0]

                # Extract names and values for plotting
                names = [node['category'] for node in level_0_nodes]
                values = [node['value'] for node in level_0_nodes]

                if Task == 0:
                    # iterate through standard colors to make sure colors are the same for all tasks
                    colors = []
                    color_i = -1
                    num_colors = len(names)
                    # Generate a range of colors from the colormap
                    colors_orig = [self.cmap(i / num_colors) for i in range(num_colors)]
                    name_color_dict = {}
                    for name in names:
                        color_i += 1
                        if name == 'Unaccounted':  # Change 'unaccoutne' to grey
                            name_color_dict[name] = 'grey' 
                        else:
                            name_color_dict[name] = colors_orig[color_i]

                # Now plot
                plt.subplot(self.ydim,self.xdim,Task+1)
                plt.subplots_adjust(hspace=0.6,wspace=0.2)
                y = 0
                for i in range(len(names)):
                    plt.bar("Total Level 0", values[i], bottom=y, label=names[i], edgecolor="black", color = name_color_dict[names[i]])
                    # plot cummulated bar
                    y += values[i]
                    plt.bar(names[i], values[i], edgecolor="black", color = name_color_dict[names[i]])
 
                plt.xticks(rotation=270)
                plt.ylabel('Runtime [sec]')
                plt.legend(fontsize='small')
                plt.title('Task ' + self.task_names[Task])
            plt.show()
            plt.close()
            
            ### first plot is done, now plot regions of level as function of tasks ###
            # get all names and values from all tasks
            names_per_task = []
            values_per_task = []
            for Task in range(self.N_Tasks):   
                result_list = self.timer_list_all_files[Task]
                level_0_nodes = [node for node in result_list[Step] if node['level'] == 0]

                # Extract names and values for plotting
                names = [node['category'] for node in level_0_nodes]
                values = [node['value'] for node in level_0_nodes]

                names_per_task.append(names)
                values_per_task.append(values)
            
            plt.rc('font',family='serif')
            plt.rcParams.update({'font.size': 8})
            plt.figure(figsize=(self.xdim*5,self.ydim*5))
            plt.suptitle(' Step ' + str(Active_Steps[Step]), fontsize = 14)
            
            # define layout of subplots
            xdim_regions = 4
            ydim_regions = int(len(names_per_task[0])/xdim_regions)+1

            # now iterate through all regions
            for ind, name in enumerate(names_per_task[0]):
                plt.subplot(xdim_regions,ydim_regions,ind + 1)
                plt.subplots_adjust(hspace=0.4,wspace=0.2)
                plt.title(name)
                for Task in range(self.N_Tasks):
                    # check if name is available - should always be the case!
                    if name not in names_per_task[Task]:
                        print("Cant find Name in Task ", Task, " at Step ", Step)
                        plt.bar(str(Task), 0)
                        continue
                    idx = np.where(np.array(names_per_task[Task]) == name)[0][0]
                    plt.bar(str(Task), values_per_task[Task][idx])

                plt.xlabel('Task')
                plt.ylabel('Runtime [sec]')
            plt.show()
            plt.close()

    def plot_total_time_per_Step(self, steps_to_plot = []):
        """ 
        This function plots the total time per step for all tasks normalized over all tasks.
        If steps_to_plot is not defined, all steps are plotted. The code checks if the steps are within the range of the data.
        It also calculates the uncertainties between the tasks, but as they are very small they are not plotted.
        """
        # check if sub steps are defined and if they are within range
        Active_Steps, N_Steps =  self.get_steps_for_plotting( steps_to_plot )

        total_time = np.zeros([self.N_Tasks, N_Steps])
        mean_time = np.zeros(N_Steps)
        uncerts = np.zeros(N_Steps)   
        
        for Step in range(N_Steps):
            for Task in range(self.N_Tasks):
                result_list = self.timer_list_all_files[Task]
                level_0_nodes = [node for node in result_list[Step] if node['level'] == 0]
                
                # Extract names and values for plotting
                values = np.array([node['value'] for node in level_0_nodes])
                total_time[Task,Step] = np.sum(values)
            
            mean_time[Step] = np.mean(total_time[:,Step])
            uncerts[Step] = np.max(abs(total_time[:,Step] - mean_time[Step]))

        plt.rc('font',family='serif')
        plt.figure(figsize=(20,5))
        plt.rcParams.update({'font.size': 12})
        
        plt.step(Active_Steps, mean_time, color='black',where='mid')
        #plt.fill_between(np.arange(Steps[0],Steps[1],1), mean_time-uncerts, mean_time+uncerts, color='grey', alpha=0.5)
        
        plt.yscale('log')
        plt.xlabel('Number of step')
        plt.ylabel('Runtime [sec]')
        
        plt.title('Total Time per Step normalized over all Tasks')
        plt.show()
    
    def plot_subregion_for_all_steps(self, which_level, which_name, steps_to_plot=[]):
        """
        This function plots the subregions for a certain level and name for all tasks.
        It produces two plots:
        1. A bar plot with the subregions as a function of tasks
        2. A bar plot with the tasks as a function of subregions
        """
        # check if sub steps are defined and if they are within range
        Active_Steps, N_Steps = self.get_steps_for_plotting( steps_to_plot )
        
        total_time = np.zeros([self.N_Tasks,N_Steps])
    
        for Step in range(N_Steps):
            plt.rc('font',family='serif')
            plt.rcParams.update({'font.size': 8})
            plt.figure(figsize=(self.xdim*5,self.ydim*5))
            plt.suptitle(' Step ' + str(Step), fontsize = 14)
            
            Task_values = []
            Task_names = []
            for Task in range(self.N_Tasks):
                result_list = self.timer_list_all_files[Task]
                Sub_node = result_list[Step]
                for i in range(which_level):
                    Sub_node = [ node['children'] for node in Sub_node if node['category'] == which_name[i] ]
                    if len(Sub_node) == 0:
                        print(" Tag ", which_name[i], " not availiable in Task ", self.task_names[Task], " at Step ", Step)
                        break
                    else:
                        Sub_node = Sub_node[0]

                level_nodes = [node for node in Sub_node if node['level'] == which_level ]
                values = np.array([node['value'] for node in level_nodes])
                total_time[Task,Step] = np.sum(values)
                names = [node['category'] for node in level_nodes]

                Task_values.append(values)
                Task_names.append(names)
                
                if Task == 0:
                    # iterate through standard colors
                    colors = []
                    color_i = -1
                    num_colors = len(names)
                    # Generate a range of colors from the colormap
                    colors_orig = [self.cmap(i / num_colors) for i in range(num_colors)]
                    name_color_dict = {}
                    for name in names:
                        color_i += 1
                        if name == 'Unaccounted':  # Change 'Unaccounted' to grey
                            name_color_dict[name] = 'grey' 
                        else:
                            name_color_dict[name] = colors_orig[color_i]

                plt.subplot(self.ydim,self.xdim,Task+1)
                plt.subplots_adjust(hspace=0.4,wspace=0.2)
                y = 0
                for i in range(len(names)):
                    plt.bar("Total at level " + str(which_level), values[i], bottom=y, label=names[i], color = name_color_dict[names[i]], edgecolor="black")
                    y += values[i]
                    plt.bar(names[i], values[i], edgecolor="black", color = name_color_dict[names[i]])

                plt.xticks(rotation=270)
                plt.ylabel('Runtime [sec]')
                plt.legend(fontsize='small')
                plt.title('Task ' + self.task_names[Task] + " Subregion: " + which_name[which_level-1] )
            plt.show()
            plt.close()
            
            # done with first plot, now do combined plot comparing all tasks
            #check if lists contain same values otherwise we have a problem!!!
            for thistask_names in Task_names[1:]:
                # Values in list1 but not in list2
                unique_values_in_list1 = [val for val in thistask_names if val not in Task_names[0]]
                # Values in list2 but not in list1
                unique_values_in_list2 = [val for val in Task_names[0] if val not in thistask_names]
                if len(unique_values_in_list1) > 0 or len(unique_values_in_list2) > 0:
                    print("Values in list1 but not in list2:", unique_values_in_list1)
                    print("Values in list2 but not in list1:", unique_values_in_list2)
            
            # define layout of subplots
            xdim_regions = 4
            ydim_regions = int(len(Task_names)/xdim_regions)+1
            
            plt.rc('font',family='serif')
            plt.rcParams.update({'font.size': 12})
            plt.figure(figsize=(self.xdim*5,self.ydim*5))
            plt.suptitle(" Subregion: " + which_name[which_level-1] + " at Step " + str(Step))
            value = 0
            for ind, name in enumerate(Task_names[0]):
                value = np.zeros(self.N_Tasks)
                
                plt.subplot(xdim_regions,ydim_regions,ind + 1)
                plt.subplots_adjust(hspace=0.4,wspace=0.2)
                plt.title(name)

                for j in range(self.N_Tasks):
                    value[j] = Task_values[j][ np.array(Task_names[j]) == name ]

                plt.bar(self.task_names, value, edgecolor="black", color = name_color_dict[name] )

                plt.xlabel('Task')
                plt.ylabel('Runtime [sec]')
            plt.show()
            plt.close()


if __name__ == '__main__':
    # intialize class and read data within step range
    TimerDetails = TimerDetailsPlottingClass([0,10]) # [0,10] is the range of steps to be  read - change to values you want to read
            
    # plot total mean time per step
    TimerDetails.plot_total_time_per_Step([])  # [] is the range of steps to be plotted - have to be within ranges of read data. if empty all steps are plotted
    
    # plot level=0 nodes for each timestep as bar plot
    TimerDetails.plot_main_level([]) # [] is the range of steps to be plotted - have to be within ranges of read data. if empty all steps are plotted

    # plot details of subregion for certain number of steps
    # plot a subregion for all tasks for all steps with name "CPU_GRAVITY_TREE" and level 1 (this has to agree - see output files to identify name and level!!!). 
    # [] is the range of steps to be plotted - have to be within ranges of read data. if empty all steps are plotted
    TimerDetails.plot_subregion_for_all_steps(1, ["CPU_GRAVITY_TREE"],[]) 
    