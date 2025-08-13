import gradio as gr
import pandas as pd
from typing import Tuple
from xml.etree import ElementTree as ET
from mpra_graphing import create_genome_track_plot

def file_to_df(file: str) -> pd.DataFrame:
    if file.endswith('.csv'):
        return pd.read_csv(file)
    if file.endswith('.xlsx'):
        return pd.read_excel(file)
    raise ValueError("Unsupported file format. Please upload a CSV or Excel file.")

# def update_df(file: str) -> Tuple[pd.DataFrame, str, str, pd.DataFrame]:
#     df = file_to_df(file)
#     log_output = ""
#     style = ET.Element("style")
#     style.text = ""

#     # Find control columns
#     control_indices = [i for i, col in enumerate(df.columns) if 'ctrl' in col.lower() or 'control' in col.lower()]
#     for index in control_indices:
#         style.text += f"#df thead th:nth-child({index + 1}) {{ background-color: #37773e !important; }}\n"
#         style.text += f"#df tbody td:nth-child({index + 1}) {{ background-color: #37773e !important; }}\n"
    
#     log_output += f"Found {len(control_indices)} control columns: {', '.join(df.columns[i] for i in control_indices)}\n"

#     # Build assignment table
#     assignment_table = pd.DataFrame({
#         "Column": df.columns,
#         "Assignment": [""] * len(df.columns)  # Empty at start, user can pick "control" or "treatment"
#     })

#     return df, log_output, ET.tostring(style, encoding='unicode'), assignment_table

def update_df(file: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    df = file_to_df(file)

    # Column "bp" should be the first column if it exists
    if 'bp' in df.columns:
        bp_col = df.pop('bp')
        df.insert(0, 'bp', bp_col)

    # Get potential control indices (columns that contain 'ctrl' or 'control')
    control_indices = [i for i, col in enumerate(df.columns) if 'ctrl' in col.lower() or 'control' in col.lower()]

    # Potential treatment indices are every column after the last control column
    # Only if there are control columns
    treatment_indices = []
    if len(control_indices) > 0:
        treatment_indices = [i for i in range(len(df.columns)) if i > max(control_indices, default=-1)]

    # Build default assignment table (empty if neither control nor treatment)
    # "bp" should be assigned as "bp"
    assignment = ['bp'] + [''] * (len(df.columns) - 1)
    for i in control_indices:
        assignment[i] = "control"
    for i in treatment_indices:
        assignment[i] = "treatment"

    # Build assignment table
    assignment_table = pd.DataFrame({
        "column": df.columns,
        "assignment": assignment,
    })
    return df, assignment_table

def update_assignment(assignment_table: pd.DataFrame) -> Tuple[pd.DataFrame, str]:
    # Assignment column should be lowercase and strip whitespace
    assignment_table['assignment'] = assignment_table['assignment'].str.lower().str.strip()

    style = ET.Element("style")
    style.text = ""

    # Get the index of the 'bp' column
    bp_index = assignment_table[assignment_table['column'] == 'bp'].index.tolist()

    # Apply style for bp column
    if bp_index:
        style.text += f"#df thead th:nth-child({bp_index[0] + 1}) {{ background-color: grey !important; }}\n"
        style.text += f"#df tbody td:nth-child({bp_index[0] + 1}) {{ background-color: grey !important; }}\n"

    # Get the indices of every column that is assigned as 'control'
    control_indices = [i for i, assignment in enumerate(assignment_table['assignment']) if assignment.lower() == 'control']

    # Get the indices of every column that is assigned as 'treatment'
    treatment_indices = [i for i, assignment in enumerate(assignment_table['assignment']) if assignment.lower() == 'treatment']

    # Apply styles for control columns
    for index in control_indices:
        style.text += f"#df thead th:nth-child({index + 1}) {{ background-color: #37773e !important; }}\n"
        style.text += f"#df tbody td:nth-child({index + 1}) {{ background-color: #37773e !important; }}\n"

    # Apply styles for treatment columns
    for index in treatment_indices:
        style.text += f"#df thead th:nth-child({index + 1}) {{ background-color: #d9534f !important; }}\n"
        style.text += f"#df tbody td:nth-child({index + 1}) {{ background-color: #d9534f !important; }}\n"

    return assignment_table, ET.tostring(style, encoding='unicode')

with gr.Blocks(title="Gonzalez's Speedy MPRA Analyzer") as demo:
    gr.Markdown("## Gonzalez's Speedy MPRA Analyzer")
    file = gr.File(interactive=True)

    with gr.Row():
        df = gr.Dataframe(interactive=True, elem_id="df",
                          label="DataFrame")
        assignment_table = gr.Dataframe(
            headers=["column", "assignment"],
            interactive=True,
            label="Column Assignments (Edit Assignment to 'control' or 'treatment')",
            elem_id="assignment_table"
        )
    style = gr.HTML(visible=False)

    file.upload(
        fn=update_df,
        inputs=[file],
        outputs=[df, assignment_table]
    )

    assignment_table.change(
        fn=update_assignment,
        inputs=assignment_table,
        outputs=[assignment_table, style],
    )

    process_btn = gr.Button("Nyah!")

    plot = gr.Plot()

    process_btn.click(
        fn=create_genome_track_plot,
        inputs=[df, assignment_table],
        outputs=plot
    )

demo.launch(favicon_path="gonzalez.png")