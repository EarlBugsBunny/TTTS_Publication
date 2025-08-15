#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 24 16:53:09 2024

@author: lukas
"""

import pandas as pd
import matplotlib.pylab as plt
import seaborn as sns
import numpy as np
from adjustText import adjust_text
import json
from matplotlib import rcParams
# Set Arial as the default font for all plots
rcParams['font.family'] = 'DejaVu Sans'


#%%
"PCR plot"

from sklearn.decomposition import PCA

# Specify the path to your Excel file
file_path = 'normalized_data_all.xlsx'


# Read the Excel file
df = pd.read_excel(file_path)
df = df[[col for col in df.columns if not '_C4' in col]]

file_path = 'annotated_samples.xlsx'

# Read the Excel file
df_annot = pd.read_excel(file_path)

df_annot['Location'] = df_annot['Location'].str.replace('Hole', 'Defect', regex=False)
# Remove the 'isotopeLabel' column
df.drop('isotopeLabel', axis=1, inplace=True)

# Set the 'protein_Id' column as the index
df.set_index('protein_Id', inplace=True)

# Step 1: Calculate the lowest value in the DataFrame (ignoring NA values)
lowest_value = df.min().min()

# Step 2: Calculate half of the lowest value
replacement_value = lowest_value / 2

# Step 3: Replace NA values with the calculated replacement value
df.fillna(replacement_value, inplace=True)

# Function to z-score each row individually
def zscore_row(row):
    return (row - row.mean()) / row.std()

# Apply the function to each row using apply with axis=1
df = df.apply(zscore_row, axis=1)

df_annot = df_annot.drop(columns=["sampleName", 'isotopeLabel'])
df_annot = df_annot.set_index('Name')

# Apply PCA
pca = PCA(n_components=2)
pca_result = pca.fit_transform(df.transpose())

# Create a DataFrame for the PCA result
pca_df = pd.DataFrame(data=pca_result, columns=['PC1', 'PC2'], index=df.columns)

# Combine the PCA result with the annotation data
pca_df = pd.concat([pca_df, df_annot], axis=1)

# Specify the order of 'Location' labels
location_order = ['Defect', 'Control1', 'Control2', 'Control3']
pca_df['Location'] = pd.Categorical(pca_df['Location'], categories=location_order, ordered=True)

# Create a scatter plot of the PCA result with increased sizes
plt.figure(figsize=(12, 10))

# Increase dot size and modify legend, axis labels, and tick sizes
sns.scatterplot(data=pca_df, x='PC1', y='PC2', hue='TissueType', style='Location', palette='Set2', s=300)

# Add x and y labels with increased font size
plt.xlabel('Principal Component 1', size=22)
plt.ylabel('Principal Component 2', size=22)
#plt.title('PCA of all samples', size=20)

# Increase the size of x and y ticks
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)

# Increase the legend font size
plt.legend(loc='upper left', fontsize=17, title_fontsize=20, markerscale =1)

# Enable grid
plt.grid(True)

# Save the plot
plt.savefig("PCA_all.svg", format='svg')
plt.savefig("PCA_all.png", format='png')

plt.show()


#%%
"Anova Model Histogramm"

# File path to the Excel file
file_path = "anova_model_histogram.xlsx"

# Read the Excel file
df = pd.read_excel(file_path)

# Define bins using numpy
bins = np.arange(0, 1.05, 0.05)  # Creates bins from 0 to 1 with 0.05 steps

# Initialize subplots
fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)

# Iterate over each factor and create histograms
factors = ['TissueType', 'Location', 'Donor']
for i, factor in enumerate(factors):
    ax = axes[i]
    sns.histplot(data=df[df['factor'] == factor], x='p.value', bins=bins, ax=ax, kde=False, color="royalblue")
    
    # Set title based on the factor
    if factor == 'TissueType':
        ax.set_title('Tissue Type', size=30)
    else:
        ax.set_title(f'{factor}', size=30)
    
    ax.set_xlabel('p-value', size=20)
    ax.set_ylabel('Frequency', size=20)
    
    # Increase x and y ticks size
    ax.tick_params(axis='x', labelsize=16)  # Increase x ticks size
    ax.tick_params(axis='y', labelsize=16)  # Increase y ticks size

# Adjust layout and display the plot
plt.tight_layout()
plt.savefig("Anova_p_value_histo.svg", format='svg')
plt.show()



#%%import pandas as pd
"""Heat Map with only Amnion only"""

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

# Specify the path to your Excel file
file_path = 'normalized_data_all.xlsx'

# Read the Excel file
df = pd.read_excel(file_path)
df = df[[col for col in df.columns if not '_C4' in col]]

file_path = 'annotated_samples.xlsx'

# Read the Excel file
df_annot = pd.read_excel(file_path)

df = df[[col for col in df.columns if not '_C4' in col]]
df_annot = df_annot[df_annot["Location"] != "Control4"]


df_annot['Location'] = df_annot['Location'].str.replace('Hole', 'Defect', regex=False)
# Remove the 'isotopeLabel' column
df.drop('isotopeLabel', axis=1, inplace=True)

# Set the 'protein_Id' column as the index
df.set_index('protein_Id', inplace=True)

# Step 1: Calculate the lowest value in the DataFrame (ignoring NA values)
lowest_value = df.min().min()

# Step 2: Calculate half of the lowest value
replacement_value = lowest_value / 2

# Step 3: Replace NA values with the calculated replacement value
df.fillna(replacement_value, inplace=True)

# Function to z-score each row individually
def zscore_row(row):
    return (row - row.mean()) / row.std()

# Apply the function to each row using apply with axis=1
df = df.apply(zscore_row, axis=1)

# Drop unnecessary columns and set the index
df_annot = df_annot.drop(columns=["sampleName", 'isotopeLabel'])
df_annot = df_annot.set_index('Name')

# Define the types to include
include_types = ['Amnion']

# Filter the DataFrame
df_annot = df_annot[df_annot['TissueType'].isin(include_types)]

# Extract the row indices from df_annot
columns_to_keep = df_annot.index.tolist()

# Keep only the columns in df that are in columns_to_keep
df = df[columns_to_keep]

# Define grey color palette
palette_color = "Greys"
donor = df_annot.pop("Donor")
palette = sns.color_palette(palette_color, len(donor.unique()))
lut = dict(zip(donor.unique(), palette))
row_colors_donor = donor.map(lut)

location = df_annot.pop("Location")
palette = sns.color_palette(palette_color, len(location.unique()))
lut = dict(zip(location.unique(), palette))
row_colors_location = location.map(lut)

# Combine row colors for both categories
combined_df = pd.concat([row_colors_location, row_colors_donor], axis=1)
combined_df.columns = ['Location', 'Donor']

# Define clustering methods and metrics (optional)
methods = ["single", "complete", "average", "weighted", "centroid", "median", "ward"]
metrics = ["braycurtis", "canberra", "chebyshev", "cityblock", "correlation", "cosine", "dice", "euclidean", "hamming", "jaccard", "jensenshannon", "kulczynski1", "mahalanobis", "matching", "minkowski", "rogerstanimoto", "russellrao", "seuclidean", "sokalmichener", "sokalsneath", "sqeuclidean", "yule"]

# Create a clustermap
clustermap = sns.clustermap(df, row_cluster=True, metric="euclidean", method="weighted", col_colors=combined_df, cmap="RdBu")

# Remove y-axis labels on the right side
clustermap.ax_heatmap.yaxis.set_tick_params(right=False)
clustermap.ax_heatmap.set_yticklabels([])  # Hide y-tick labels

# Function to rename columns
def rename_column(col):
    col = col.rstrip('A') 
    donor, location = col.split('_')
    location = location.replace('H', 'D')
    return f"Donor {donor}, {location}"

# Apply renaming function to x-axis labels
clustermap.ax_heatmap.set_xticklabels([rename_column(col.get_text()) for col in clustermap.ax_heatmap.get_xticklabels()], fontsize=14)

# Remove the title
# clustermap.fig.suptitle("Heatmap of Amnion Samples Hierarchical Clustered", y=1.05, size=20)  # Removed title

# Add x and y labels
ax_heatmap = clustermap.ax_heatmap
ax_heatmap.set_xlabel("Samples", size=20)
ax_heatmap.set_ylabel("Proteins", size=20)

# Save the plot
plt.savefig("heatmap_amnion.svg", dpi=300, format='svg', bbox_inches='tight')
plt.savefig("heatmap_amnion.png", dpi=300, format='png', bbox_inches='tight')

plt.show()


#%%
"Vulcano plot amnion "

# Specify the path to your Excel file
file_path = 'amnion_hole_vs_c3_and_C2.xlsx'

# Read the Excel file
df = pd.read_excel(file_path)


plt.scatter(x=df['diff'],y=df['FDR'].apply(lambda x:-np.log10(x)),s=3,color = "grey",label="Not significant")

# highlight down- or up- regulated genes
down = df[(df['diff']<=-2)&(df['FDR']<=0.05)]
up = df[(df['diff']>=2)&(df['FDR']<=0.05)]

plt.scatter(x=down['diff'],y=down['FDR'].apply(lambda x:-np.log10(x)),s=3,label="Down-regulated",color="lightskyblue")
plt.scatter(x=up['diff'],y=up['FDR'].apply(lambda x:-np.log10(x)),s=3,label="Up-regulated",color="tomato")


# top_few = df[(df['diff']>=2)&(df['FDR']<=0.3)]
# texts=[]
# for i,r in top_few.iterrows():
#     texts.append(plt.text(x=r['diff'],y=-np.log10(r['FDR']),s=top_few.at[i,"gene_name"]))
    
# down_few = df[(df['diff']<=-2)&(df['FDR']<=0.3)]

# for i,r in down_few.iterrows():
#     texts.append(plt.text(x=r['diff'],y=-np.log10(r['FDR']),s=down_few.at[i,"gene_name"]))


#adjust_text(texts,explode_radius=400,force_text=(1,1), force_static=(0.2,0.2), arrowprops=dict(arrowstyle="-", color='red', lw=0.5))
plt.xlabel("log2FC", size = 20)
plt.ylabel("-log(FDR)", size = 20)
plt.axvline(-2,color="red",linestyle="--")
plt.axvline(2,color="red",linestyle="--")
plt.axhline(-np.log10(0.1),color="red",linestyle="--")
plt.xticks(fontsize=18)
plt.yticks(fontsize=18)
#plt.xlim(-6,3.5)
#plt.title("Vulcano Plot Amnion Hole versus Control 2 and 3")
#plt.legend(loc="upper right")
plt.grid(True)
plt.savefig("vulcaon_plot_amnion.svg", format='svg')
plt.show()



#%%
"Rank based plot for amnion"


import pandas as pd
import matplotlib.pyplot as plt

# Replace 'your_file.tsv' with the path to your TSV file
file_path = 'amnion_enrichment.RCTM.tsv'

# Read the TSV file
df_enrichment = pd.read_csv(file_path, sep='\t')

# Assuming you have a separate DataFrame 'df' containing 'gene_name' and 'diff' columns
# Example: df = pd.read_csv('some_data_file.csv')

for i in range(len(df_enrichment)):
    gene_list = df_enrichment.loc[i, "matching proteins in your input (labels)"].split(",")
    GO_term = df_enrichment.loc[i,"#term ID"] + ": " + df_enrichment.loc[i,"term description"]
    
    # Sort the dataframe by differential expression to create a rank-based system
    df_sorted = df.sort_values(by='diff', ascending=False).reset_index(drop=True)
    
    # Add a rank column
    df_sorted['rank'] = df_sorted.index + 1
    
    # Identify the positions of the genes from the second list
    highlighted_genes = df_sorted[df_sorted['gene_name'].isin(gene_list)]
    
    # Plot the rank-based system
    plt.figure(figsize=(4, 8))  # Increased figure size for better clarity
    
    # Plot points for all genes
    plt.scatter(df_sorted['diff'], df_sorted['rank'], color='darkblue', s=10, label='All Genes')
    
    # Highlight the genes from the second list with horizontal lines
    for _, row in highlighted_genes.iterrows():
        plt.hlines(y=row['rank'], xmin=df_sorted["diff"].min(), xmax=df_sorted["diff"].max(), color='red', linewidth=1)
        # Optionally, add text labels for highlighted genes
        # plt.text(row['diff'], row['rank'], row['gene_name'], color='red', fontsize=12, ha='right', va='center')
        
    # Adjust labels and title
    plt.xlabel('Differential Expression', size=20)
    plt.ylabel('Rank', size=20)
    # Adjust title to span two lines
    plt.title(GO_term.replace(":", ":\n"), size=24)  # Replacing ':' with ':\n' to create a new line
    
    # Increase the size of x and y ticks
    plt.xticks(fontsize=16)
    plt.yticks(fontsize=16)
    
    # Turn off grid lines
    plt.grid(False)
    
    # Save the plot with a descriptive file name
    plt.savefig(f"AmnionReactome_{df_enrichment.loc[i,'#term ID']}.svg", format='svg')
    plt.show()


#%%
"""Heat Map with only Chorion only"""


import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

# Specify the path to your Excel file
file_path = 'normalized_data_all.xlsx'

# Read the Excel file
df = pd.read_excel(file_path)

file_path = 'annotated_samples.xlsx'

# Read the Excel file
df_annot = pd.read_excel(file_path)

df = df[[col for col in df.columns if not '_C4' in col]]
df_annot = df_annot[df_annot["Location"] != "Control4"]

# Remove the 'isotopeLabel' column
df.drop('isotopeLabel', axis=1, inplace=True)

# Set the 'protein_Id' column as the index
df.set_index('protein_Id', inplace=True)

# Step 1: Calculate the lowest value in the DataFrame (ignoring NA values)
lowest_value = df.min().min()

# Step 2: Calculate half of the lowest value
replacement_value = lowest_value / 2

# Step 3: Replace NA values with the calculated replacement value
df.fillna(replacement_value, inplace=True)

# Function to z-score each row individually
def zscore_row(row):
    return (row - row.mean()) / row.std()

# Apply the function to each row using apply with axis=1
df = df.apply(zscore_row, axis=1)

# Drop unnecessary columns and set the index
df_annot = df_annot.drop(columns=["sampleName", 'isotopeLabel'])
df_annot = df_annot.set_index('Name')

# Define the types to include
include_types = ['Chorion']

# Filter the DataFrame
df_annot = df_annot[df_annot['TissueType'].isin(include_types)]

# Extract the row indices from df_annot
columns_to_keep = df_annot.index.tolist()

# Keep only the columns in df that are in columns_to_keep
df = df[columns_to_keep]

# Define grey color palette
palette_color = "Greys"
donor = df_annot.pop("Donor")
palette = sns.color_palette(palette_color, len(donor.unique()))
lut = dict(zip(donor.unique(), palette))
row_colors_donor = donor.map(lut)

location = df_annot.pop("Location")
palette = sns.color_palette(palette_color, len(location.unique()))
lut = dict(zip(location.unique(), palette))
row_colors_location = location.map(lut)

# Combine row colors for both categories
combined_df = pd.concat([row_colors_location, row_colors_donor], axis=1)
combined_df.columns = ['Location', 'Donor']

# Define clustering methods and metrics (optional)
methods = ["single", "complete", "average", "weighted", "centroid", "median", "ward"]
metrics = ["braycurtis", "canberra", "chebyshev", "cityblock", "correlation", "cosine", "dice", "euclidean", "hamming", "jaccard", "jensenshannon", "kulczynski1", "mahalanobis", "matching", "minkowski", "rogerstanimoto", "russellrao", "seuclidean", "sokalmichener", "sokalsneath", "sqeuclidean", "yule"]

# Create a clustermap
clustermap = sns.clustermap(df, row_cluster=True, metric="euclidean", method="weighted", col_colors=combined_df, cmap="RdBu")

# Remove y-axis labels on the right side
clustermap.ax_heatmap.yaxis.set_tick_params(right=False)
clustermap.ax_heatmap.set_yticklabels([])  # Hide y-tick labels

# Function to rename columns
def rename_column(col):
    col = col.rstrip('A') 
    donor, location = col.split('_')
    location = location.replace('H', 'D')
    return f"Donor {donor}, {location}"

# Apply renaming function to x-axis labels
clustermap.ax_heatmap.set_xticklabels([rename_column(col.get_text()) for col in clustermap.ax_heatmap.get_xticklabels()], fontsize=14)

# Remove the title
# clustermap.fig.suptitle("Heatmap of Amnion Samples Hierarchical Clustered", y=1.05, size=20)  # Removed title

# Add x and y labels
ax_heatmap = clustermap.ax_heatmap
ax_heatmap.set_xlabel("Samples", size=20)
ax_heatmap.set_ylabel("Proteins", size=20)

# Save the plot
plt.savefig("heatmap_chorion.svg", dpi=300, format='svg', bbox_inches='tight')
plt.savefig("heatmap_chorion.png", dpi=300, format='png', bbox_inches='tight')

plt.show()

#%%


"Vulcano plot chorion"

import pandas as pd
import matplotlib.pyplot as plt

# Load the Excel file
mapping_df = pd.read_excel('chorion_hole_vs_c3_and_C2.xlsx')

# Extract gene_name and protein_Id mapping
gene_to_protein = mapping_df.set_index('gene_name')['protein_Id']

# Genes of interest
genes_of_interest = ['NEXN', 'EPIPL', 'POF1B', 'MTAP2', 'UPK1B', 'INVO', 'PKP2']

# Get protein IDs for the genes of interest
protein_ids_of_interest = gene_to_protein[genes_of_interest]

# Assuming df is your main DataFrame
hole_positions = ['1_HC', '3_HC', '6_HC', '7_HC', '5_HC']
control_regions = ['1_C3C', '2_C4C', '3_C3C', '5_C3C', '6_C3C', '7_C4C']

# Filter the main DataFrame using protein IDs
filtered_df = df.loc[protein_ids_of_interest, hole_positions + control_regions]


# Reshape the data for each gene
for gene, protein_id in zip(genes_of_interest, protein_ids_of_interest):
    # Prepare data for plotting
    hole_values = filtered_df.loc[protein_id, hole_positions].values
    control_values = filtered_df.loc[protein_id, control_regions].values
    
    # Create a long-format DataFrame
    plot_data = pd.DataFrame({
        'Expression': list(hole_values) + list(control_values),
        'Category': ['Hole Position'] * len(hole_values) + ['Control Region'] * len(control_values)
    })
    
    # Create the box plot with points
    plt.figure(figsize=(8, 6))
    sns.boxplot(data=plot_data, x='Category', y='Expression', palette='Set2', width=0.6)
    sns.stripplot(data=plot_data, x='Category', y='Expression', color='black', alpha=0.7, jitter=True)
    plt.title(f'Expression Distribution for {gene} ({protein_id})')
    plt.ylabel('Expression')
    plt.xlabel('Category')
    plt.grid(axis='y', linestyle='--', alpha=0.7)
    plt.show()

#%%
"Specific Genes (significant) of chorion"


# Assuming df is your DataFrame
hole_positions = ['1_HC', '3_HC', '6_HC', '7_HC', '5_HC']
control_regions = ['1_C3C', '2_C4C', '3_C3C', '5_C3C', '6_C3C', '7_C4C']
genes_of_interest = ['NEXN', 'EPIPL', 'POF1B', 'MTAP2', 'UDIUB', 'INVO', 'PKP2']

# Filter DataFrame
filtered_df = df.loc[genes_of_interest, hole_positions + control_regions]

# Create scatter plots
for gene in genes_of_interest:
    plt.figure(figsize=(8, 6))
    plt.scatter(filtered_df.loc[gene, hole_positions], filtered_df.loc[gene, control_regions], alpha=0.7)
    plt.title(f'Scatter plot for {gene}')
    plt.xlabel('Hole Positions')
    plt.ylabel('Control Regions')
    plt.grid(True)
    plt.show()


from matplotlib.ticker import FuncFormatter

# Set up the panel grid
n_genes = len(genes_of_interest)
n_cols = 2  # Number of columns in the grid
n_rows = -(-n_genes // n_cols)  # Calculate rows needed (ceiling division)

fig, axes = plt.subplots(n_rows, n_cols, figsize=(15, n_rows * 5), constrained_layout=True)

# Flatten axes for easier iteration if n_rows or n_cols > 1
axes = axes.flatten()

# Custom formatter for one decimal place
def format_ticks(value, _):
    return f'{value:.1f}'

formatter = FuncFormatter(format_ticks)

# Create box plots for each gene
for i, (gene, protein_id) in enumerate(zip(genes_of_interest, protein_ids_of_interest)):
    # Prepare data for plotting
    hole_values = filtered_df.loc[protein_id, hole_positions].values
    control_values = filtered_df.loc[protein_id, control_regions].values
    
    # Create a long-format DataFrame
    plot_data = pd.DataFrame({
        'Expression': list(hole_values) + list(control_values),
        'Category': ['Hole Position'] * len(hole_values) + ['Control Region'] * len(control_values)
    })
    
    # Plot on the corresponding subplot
    sns.boxplot(
        data=plot_data, x='Category', y='Expression', palette='Set2', width=0.6, ax=axes[i]
    )
    sns.stripplot(
        data=plot_data, x='Category', y='Expression', color='black', alpha=0.7, jitter=True,size=9, ax=axes[i]
    )
    axes[i].set_title(f'{gene} ({protein_id})', fontsize= 20)
    axes[i].set_ylabel('Normalized Expression', fontsize= 20)
    axes[i].set_xlabel("")
    axes[i].tick_params(axis='x', labelsize=20)  # Adjust x-axis tick label size
    axes[i].tick_params(axis='y', labelsize=20)  # Adjust y-axis tick label size
    axes[i].grid(axis='y', linestyle='--', alpha=0.7)
    axes[i].yaxis.set_major_formatter(formatter)  # Apply custom formatter to y-axis ticks

# Hide unused subplots
for j in range(i + 1, len(axes)):
    axes[j].axis('off')

plt.suptitle('Expression Distributions by Gene', fontsize=16, weight='bold')
plt.savefig('expression_distributions.svg', format='svg')

plt.show()


#%%
"Rank based plot chorion"


import pandas as pd
import matplotlib.pyplot as plt

# Replace 'your_file.tsv' with the path to your TSV file
file_path = 'Chorion_enrichment.RCTM.tsv'

# Read the TSV file
df_enrichment = pd.read_csv(file_path, sep='\t')

# Example DataFrame 'df' containing 'gene_name' and 'diff' columns
# Make sure to replace this with the actual DataFrame you're using
# df = pd.read_csv('some_data_file.csv')

for i in range(len(df_enrichment)):
    gene_list = df_enrichment.loc[i, "matching proteins in your input (labels)"].split(",")
    GO_term = df_enrichment.loc[i,"#term ID"] + ": " + df_enrichment.loc[i,"term description"]
    
    # Sort the dataframe by differential expression to create a rank-based system
    df_sorted = df.sort_values(by='diff', ascending=False).reset_index(drop=True)
    
    # Add a rank column
    df_sorted['rank'] = df_sorted.index + 1
    
    # Identify the positions of the genes from the second list
    highlighted_genes = df_sorted[df_sorted['gene_name'].isin(gene_list)]
    
    # Plot the rank-based system
    plt.figure(figsize=(7, 8))  # Increased figure size for better clarity
    
    # Plot points for all genes
    plt.scatter(df_sorted['diff'], df_sorted['rank'], color='darkblue', s=10, label='All Genes')
    
    # Highlight the genes from the second list with horizontal lines
    for _, row in highlighted_genes.iterrows():
        plt.hlines(y=row['rank'], xmin=df_sorted["diff"].min(), xmax=df_sorted["diff"].max(), color='red', linewidth=1)
        # Optionally, add text labels for highlighted genes
        # plt.text(row['diff'], row['rank'], row['gene_name'], color='red', fontsize=12, ha='right', va='center')
    
    # Adjust labels and title
    plt.xlabel('Differential Expression', size=20)
    plt.ylabel('Rank', size=20)
    # Adjust title to span two lines after 'of'
    title_text = GO_term.replace("of", "of\n")
    title_text = GO_term.replace(":", ":\n")
    plt.title(title_text, size=24)  # Use the new title with newline
    
    # Increase the size of x and y ticks
    plt.xticks(fontsize=16)
    plt.yticks(fontsize=16)
    
    # Turn off grid lines
    plt.grid(False)
    
    # Save the plot with a descriptive file name
    plt.savefig(f"Chorioneactome_{df_enrichment.loc[i,'#term ID']}.svg", format='svg')
    plt.show()

#%%
"Graphic for Donor distribution"

import matplotlib.pyplot as plt

# Data from the table
donors = ['Donor 1', 'Donor 2', 'Donor 3', 'Donor 4', 'Donor 5', 'Donor 6', 'Donor 7', "Donor 8"]
week_of_intervention = [26.1428571428571, 16, 16.5714285714286, 26.5714285714286, 25.1428571428571, 19.4285714285714, 17, 14.5714285714285714]
week_of_birth = [30.2857142857143, 32.8571428571429, 34.2857142857143, 31.5714285714286, 32, 29.4285714285714, 34.7142857142857, 33]

# Reverse the order of donors for plotting to make Donor 1 appear at the top
donors.reverse()
week_of_intervention.reverse()
week_of_birth.reverse()

# Create the plot
plt.figure(figsize=(10, 6))

# Common settings for all donors
line_color = 'royalblue'
line_thickness = 3  # Thicker lines
point_size = 150  # Larger points

for i, donor in enumerate(donors):
    # Plot the line connecting intervention and birth points
    plt.plot(
        [week_of_intervention[i], week_of_birth[i]],
        [donor, donor],
        color=line_color,
        linewidth=line_thickness
    )
    # Plot the points for intervention and birth
    plt.scatter([week_of_intervention[i], week_of_birth[i]], [donor, donor],
                color=line_color, s=point_size)

# Adding labels and title
plt.xlabel('Gestational age [Weeks]', fontsize = 18)
plt.ylabel('')
plt.grid(True, linestyle='--', alpha=0.6)

# Customize y-axis to show donor names
plt.yticks(range(len(donors)), donors)

plt.xticks(fontsize=14)
plt.yticks(range(len(donors)), donors, fontsize=14)

# Display the plot
plt.tight_layout()
plt.show()

#%%
import matplotlib.pyplot as plt

# Data from the table
donors = ['Donor 1', 'Donor 2', 'Donor 3', 'Donor 4', 'Donor 5', 'Donor 6', 'Donor 7', "Donor 8"]
week_of_intervention = [26.1428571428571, 16, 16.5714285714286, 26.5714285714286, 25.1428571428571, 19.4285714285714, 17, 14.5714285714285714]
week_of_birth = [30.2857142857143, 32.8571428571429, 34.2857142857143, 31.5714285714286, 32, 29.4285714285714, 34.7142857142857, 33]

# Reverse the order of donors for plotting to make Donor 1 appear at the top
donors.reverse()
week_of_intervention.reverse()
week_of_birth.reverse()

# Create the plot
plt.figure(figsize=(10, 6))

# Common settings for all donors
line_color = 'royalblue'
line_thickness = 3  # Thicker lines
point_size = 150  # Larger points
cross_size = 150  # Cross size

for i, donor in enumerate(donors):
    # Plot the line connecting intervention and birth points
    plt.plot(
        [week_of_intervention[i], week_of_birth[i]],
        [donor, donor],
        color=line_color,
        linewidth=line_thickness
    )
    # Plot a cross at the intervention time
    plt.scatter(week_of_intervention[i], donor, color=line_color, s=cross_size, marker='x', linewidths=2, label='Intervention' if i == 0 else "")
    # Plot a point at the birth time
    plt.scatter(week_of_birth[i], donor, color=line_color, s=point_size, marker='o', label='Birth' if i == 0 else "")

# Set x-axis limits
plt.xlim(0, 40)

# Adding labels and title
plt.xlabel('Gestational age [Weeks]', fontsize=20)
plt.ylabel('')
plt.grid(True, linestyle='--', alpha=0.6)

# Customize y-axis to show donor names
plt.yticks(range(len(donors)), donors)

# Adjust font sizes
plt.xticks(fontsize=20)
plt.yticks(fontsize=20)

# Add a legend
plt.legend(fontsize=20, loc='upper left')

# Save the plot as an SVG file
plt.tight_layout()
plt.savefig('plot_gestation.svg', format='svg')  # Save as SVG

# Display the plot
plt.show()

























