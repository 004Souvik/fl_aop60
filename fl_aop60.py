
# ============================================================
# FL_AOP60_predictor
# AOP60-informed quantitative hepatotoxicity prediction
# ============================================================

import shap
import streamlit as st
import pandas as pd
import numpy as np
import joblib
import os
import io
import warnings
import matplotlib.pyplot as plt

from rdkit import Chem
from rdkit.Chem import Descriptors
from mordred import Calculator, descriptors

warnings.filterwarnings("ignore")

# ============================================================
# PAGE CONFIGURATION
# ============================================================

st.set_page_config(
    page_title="FL_AOP60_predictor",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# ============================================================
# CUSTOM CSS
# ============================================================

st.markdown("""
<style>

#MainMenu {
    visibility: hidden;
}

footer {
    visibility: hidden;
}

header {
    visibility: visible;
}

[data-testid="stHeader"] {
    background: transparent;
}

[data-testid="stSidebarCollapsedControl"] {
    display: flex !important;
    visibility: visible !important;
    opacity: 1 !important;
    pointer-events: auto !important;
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 2rem;
}

.main-title {
    font-size: 32px;
    font-weight: 700;
    color: #164E63;
}

.subtitle {
    font-size: 15px;
    color: #64748b;
}

.section-title {
    font-size: 22px;
    font-weight: 600;
    color: #164E63;
}

.result-box {
    background-color: #F0F9FF;
    padding: 20px;
    border-radius: 10px;
    border: 1px solid #BAE6FD;
}

</style>
""", unsafe_allow_html=True)

#data loading
data = joblib.load("data.joblib")

cell_model = data[0]
prot_model = data[1]
cell_tr = data[2]
prot_tr = data[3]
cell_te = data[4]
prot_te = data[5]
cell_des = data[6]
prot_des = data[7]
cell_xtr = cell_tr.iloc[:,:-1]
prot_xtr = prot_tr.iloc[:,:-1]


def scale(df1, df2):
    avg = df1.mean()
    stdev = df1.std()
    sc_df1 = (df1-avg)/stdev
    sc_df2 = (df2-avg)/stdev
    return sc_df1, sc_df2


cell_xtr1,__ = scale(cell_xtr, cell_xtr)
prot_xtr1,__ = scale(prot_xtr, prot_xtr)
cell_explainer = shap.Explainer(cell_model, cell_xtr1)
protein_explainer = shap.Explainer(prot_model, prot_xtr1)





def get_prediction(des, model_type):
    if model_type == "cell_based":
        cell_mdes = des[cell_des].copy()
        __, cell_mdes1 = scale(cell_tr.iloc[:,:-1], cell_mdes)
        prediction = cell_model.predict(cell_mdes1)
        prediction1 = (prediction*cell_tr.iloc[:,-1].std())+cell_tr.iloc[:,-1].mean()

    if model_type == "single_protein":
        prot_mdes = des[prot_des].copy()
        __, prot_mdes1 = scale(prot_tr.iloc[:,:-1], prot_mdes)
        prediction = prot_model.predict(prot_mdes1)
        prediction1 = (prediction*prot_tr.iloc[:,-1].std())+prot_tr.iloc[:,-1].mean()

    return prediction1


#descriptor calculation
def mordred_descriptors(mol):
    calc = Calculator(descriptors, ignore_3D=True)
    desc = calc(mol)
    return desc.asdict()


def main_des_cal(input_data):
    def process_smiles(smiles_list, add_hs=True):
        mols = []

        for smi in smiles_list:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                mols.append(None)
                continue

            if add_hs:
                mol = Chem.AddHs(mol)

            mols.append(mol)

        return mols


    input_data["SMILES"] = input_data["SMILES"].apply(
        lambda x: Chem.MolToSmiles(Chem.MolFromSmiles(x), canonical=True))

    smiles = input_data["SMILES"].values.tolist()

    smiles1 = process_smiles(smiles_list=smiles)

   
    
    calc_desc1 = []

    for mol in smiles1:
        if mol is None:
            calc_desc1.append(None)
            continue

        des1 = mordred_descriptors(mol)
        calc_desc1.append(des1)

    odf2 = pd.DataFrame(calc_desc1, index=input_data.index)
    odf2 = odf2.apply(pd.to_numeric, errors="coerce").fillna(0)
    odf2["Lipinski"] = odf2["Lipinski"].astype(int)
    odf2["GhoseFilter"] = odf2["GhoseFilter"].astype(int)


    return odf2

def main_des_cal1(smiles):

   
    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError("Invalid SMILES string provided.")

    mol = Chem.AddHs(mol)

    des1 = mordred_descriptors(mol)

    odf2 = pd.DataFrame([des1])

    odf2 = odf2.apply(
        pd.to_numeric,
        errors="coerce"
    ).fillna(0)

    for col in ["Lipinski", "GhoseFilter"]:

        if col in odf2.columns:
            odf2[col] = odf2[col].astype(int)

    return odf2


#AD
def leverage_calculator(data1: pd.DataFrame, data2: pd.DataFrame):
    '''
    This function calculates the leverage of training and test sets. \n
    data1: training set descriptor matrix (n_samples x n_features) \n
    data2: test set descriptor matrix (m_samples x n_features)'''

    data3 = data1.copy()
    data4 = data2.copy()

    if data3.shape[1] != data4.shape[1]:
        raise ValueError("Input files must have the same number of columns/features.")
    
    p_val = len(data3.columns)
    n_val = len(data3)
    h_star = 3*(p_val+1)/(n_val)
    #print(h_star)
    
    data3.insert(0, "dummey", 1)
    data4.insert(0, "dummey", 1)
    X = data3.values  # shape (n, p)
    X_test = data4.values  # shape (m, p)

    # (X^T X)^-1
    XtX_inv = np.linalg.inv(X.T @ X)

    # Leverage for training data: diag(X @ (X^T X)^-1 @ X^T)
    H_train = X @ XtX_inv @ X.T
    leverage_tr = np.diag(H_train)

    # Leverage for test data: row-wise x_i @ (X^T X)^-1 @ x_i^T
    leverage_te = np.array([x @ XtX_inv @ x.T for x in X_test])

    leverage_tr_df = pd.DataFrame(leverage_tr, columns=["Leverage Value"], index=data3.index)
    leverage_te_df = pd.DataFrame(leverage_te, columns=["Leverage Value"], index=data4.index)

    leverage_tr_df["AD Status"] = np.where(leverage_tr_df["Leverage Value"]>=h_star, "Outside AD", "Inside AD")
    leverage_te_df["AD Status"] = np.where(leverage_te_df["Leverage Value"]>=h_star, "Outside AD", "Inside AD")

    return leverage_te_df

# ============================================================
# HEADER
# ============================================================

def show_header():

    col1, col2 = st.columns([1, 5])

    with col1:
        st.markdown("## 🔍")

            

    with col2:

        st.markdown(
            '<div class="main-title">'
            'FL_AOP60_predictor'
            '</div>',
            unsafe_allow_html=True
        )

        st.markdown(
            '<div class="subtitle">'
            'AOP60 Information-Guided Quantitative '
            'Prediction of Hepatic Steatosis Potential of chemicals'
            '</div>',
            unsafe_allow_html=True
        )

    st.divider()


# ============================================================
# HOME PAGE
# ============================================================

def home_page():

    show_header()

    st.markdown(
        '<div class="section-title">'
        'Prediction of Hepatic Steatosis Potential of Chemical'
        '</div>',
        unsafe_allow_html=True
    )

    st.write(
        "Submit a chemical structure to estimate its "
        "Hepatic Steatosis potential using the selected "
        "AOP60-informed predictive model."
    )

    # --------------------------------------------------------
    # MODEL FORMAT
    # --------------------------------------------------------

    st.subheader("1. Select prediction format")

    model_format = st.selectbox(
        "Prediction format",
        [
            "Cell-based format",
            "Single protein format"
        ]
    )

    if model_format == "Cell-based format":

        model_type = "cell_based"

    else:

        model_type = "single_protein"

    # --------------------------------------------------------
    # PREDICTION MODE
    # --------------------------------------------------------

    st.subheader("2. Select prediction mode")

    prediction_mode = st.radio(
        "Input mode",
        [
            "Single mode",
            "Batch mode"
        ],
        horizontal=True
    )
    
# --------------------------------------------------------
# SINGLE MODE
# --------------------------------------------------------

    if prediction_mode == "Single mode":

        st.markdown("### Chemical structure input")

        st.write(
            "Draw a chemical structure or paste its SMILES "
            "notation directly into the molecular editor."
        )

        smiles = ""

        try:

            from streamlit_ketcher import st_ketcher

            # Unified molecular input
            # Users can draw or paste SMILES in the same editor

            smiles = st_ketcher(
                height=450,
                key="chemical_editor"
            )

        except ImportError:

            st.error(
                "Molecular editor is unavailable. "
                "Install streamlit-ketcher."
            )

            st.code(
                "pip install streamlit-ketcher"
            )

        # ----------------------------------------------------
        # RUN PREDICTION
        # ----------------------------------------------------

        if st.button(
            "Run Prediction",
            type="primary",
            use_container_width=True
        ):

            if not smiles or not str(smiles).strip():

                st.warning(
                    "Please draw a chemical structure or "
                    "enter a valid SMILES notation."
                )

            else:

                try:

                    with st.spinner(
                        "Calculating descriptors and predicting..."
                    ):

                        des = main_des_cal1(smiles=smiles)

                        prediction = get_prediction(
                            des=des,
                            model_type=model_type
                        )

                        prediction = float(prediction[0])

                        # ==========================================
                        # APPLICABILITY DOMAIN CALCULATION
                        # ==========================================

                        if model_type == "cell_based":
                            ad = leverage_calculator(
                                data1=cell_xtr,
                                data2=des[cell_des].copy()
                            )

                            threshold = 5.64

                        elif model_type == "single_protein":
                            ad = leverage_calculator(
                                data1=prot_xtr,
                                data2=des[prot_des].copy()
                            )

                            threshold = 5.91

                        ad_stat = ad["AD Status"][0]

                        # ==========================================
                        # TOXICITY CLASSIFICATION
                        # ==========================================

                        if prediction >= threshold:

                            toxicity_class = "More Toxic"

                            # Result container colors
                            result_bg = "#FDE2E2"
                            result_border = "#DC2626"
                            result_text = "#991B1B"

                        else:

                            toxicity_class = "Less Toxic"

                            # Result container colors
                            result_bg = "#DCFCE7"
                            result_border = "#16A34A"
                            result_text = "#166534"

                        # ==========================================
                        # AD STATUS COLOR
                        # ==========================================

                        if str(ad_stat).lower() in ["inside", "inside ad", "within ad"]:
                            ad_color = "#16A34A"

                        else:
                            ad_color = "#DC2626"

                    st.success("Prediction completed successfully!")

                    st.markdown("### Prediction result")

                    col1, col2 = st.columns(2)

                    with col1:

                        st.markdown(
                            f"""
                            <div style="
                            background-color: {result_bg};
                            border: 2px solid {result_border};
                            border-radius: 12px;
                            padding: 25px;
                            text-align: center;
                            margin-top: 10px;
                            ">

                            <h3 style="color: #333333; margin-bottom: 5px;">
                                Predicted quantitative value
                            </h3>

                            <h1 style="
                                color: {result_text};
                                font-size: 48px;
                                margin: 5px 0;
                            ">
                                {prediction:.2f}
                            </h1>

                            <h2 style="
                                color: {result_text};
                                margin: 5px 0;
                            ">
                                {toxicity_class}*
                            </h2>
                            <h6> *Based on training response mean</h6>

                            <hr style="border: 1px solid {result_border};">

                            <p style="color: {ad_color}; font-size: 18px; font-weight: bold;">
                                AD Status: {ad_stat}
                            </p>

                            <p style="color: #444444;">
                                Prediction format: {model_format}
                            </p>

                            </div>
                            """,
                            unsafe_allow_html=True
                        )
                    with col2:
                        if model_type == "cell_based":
                            explainer = cell_explainer
                            __, scaled_des = scale(df1=cell_xtr, df2=des[cell_des].copy())
                        
                        elif model_type == "single_protein":
                            explainer = protein_explainer
                            __, scaled_des = scale(df1=prot_xtr, df2=des[prot_des].copy())
                        
                        shap_values = explainer(scaled_des)
                        plt.rcParams.update({'font.family': 'Times New Roman', 'font.weight': 'bold', 'font.size': 14})
                        fig = plt.figure(figsize=(25,17))
                        shap.plots.waterfall(shap_values[0], max_display=20)
                        st.pyplot(plt.gcf())

                        plt.close(fig)


                    result_df = pd.DataFrame({

                        "SMILES": [smiles],

                        "Prediction": [prediction],
                        "Predicted Class": [toxicity_class],
                        "AD Status": [ad_stat],


                        "Prediction_Format": [model_format]

                    })

                    output = io.BytesIO()

                    result_df.to_excel(
                        output,
                        index=False
                    )

                    st.download_button(
                        label="Download Prediction",
                        data=output.getvalue(),
                        file_name="FL_AOP60_prediction.xlsx",
                        mime=(
                            "application/vnd.openxmlformats-officedocument."
                            "spreadsheetml.sheet"
                        )
                    )

                except Exception as e:

                    st.error(
                        f"Prediction failed: {str(e)}"
                    )

    # --------------------------------------------------------
    # BATCH MODE
    # --------------------------------------------------------

    else:

        st.markdown("### Batch chemical prediction")

        st.write(
            "Upload an Excel file containing chemical IDs "
            "in the first column and SMILES in the second column."
        )

        st.markdown(
            """
            **Expected Excel format**

            | Chemical ID | SMILES |
            |---|---|
            | CHEM_001 | CCO |
            | CHEM_002 | CC(=O)O |
            """
        )

        uploaded_file = st.file_uploader(
            "Upload Excel file",
            type=["xlsx", "xls"]
        )

        if uploaded_file is not None:

            try:

                input_df = pd.read_excel(
                    uploaded_file
                )

                if input_df.shape[1] < 2:

                    st.error(
                        "Excel file must contain at least "
                        "two columns."
                    )

                    return

                input_df = input_df.iloc[:, :2].copy()

                input_df.columns = [
                    "Chemical_ID",
                    "SMILES"
                ]

                st.write("Uploaded data preview")

                st.dataframe(
                    input_df.head(),
                    use_container_width=True
                )

                if st.button(
                    "Run Batch Prediction",
                    type="primary",
                    use_container_width=True
                ):


                    results = []

                    progress = st.progress(0)

                    status = st.empty()

                    total = len(input_df)

                    for i, row in input_df.iterrows():

                        chemical_id = row["Chemical_ID"]

                        smiles = row["SMILES"]

                        try:
                            des = main_des_cal1(smiles)
                            prediction = get_prediction(des=des, model_type=model_type)
                            if model_type == "cell_based":
                                ad = leverage_calculator(
                                    data1=cell_xtr,
                                    data2=des[cell_des].copy()
                                )
                            
                                threshold = 5.64
                            
                            elif model_type == "single_protein":
                                ad = leverage_calculator(
                                    data1=prot_xtr,
                                    data2=des[prot_des].copy()
                                )
                            
                                threshold = 5.91
                            
                            ad_stat = ad["AD Status"][0]


                            if prediction >= threshold:
                                toxicity_class = "More Toxic"
                            else:
                                toxicity_class = "Less Toxic"


                            results.append({

                                "Chemical_ID": chemical_id,

                                "SMILES": smiles,

                                "Predicted_Value": prediction[0],
                                "Predicted_Class": toxicity_class,
                                "AD Status": ad_stat,
                                "Status": "Sucess"

                            })

                        except Exception as e:

                            results.append({

                                "Chemical_ID": chemical_id,

                                "SMILES": smiles,

                                "Predicted_Value": np.nan,
                                "Predicted_Class": np.nan,
                                "AD Status": ad_stat,

                                "Status": str(e)

                            })

                        progress.progress(
                            (len(results)) / total
                        )

                        status.write(
                            f"Processed {len(results)} "
                            f"of {total} chemicals"
                        )

                    result_df = pd.DataFrame(results)

                    st.success(
                        "Batch prediction completed!"
                    )

                    st.markdown("### Prediction results")

                    st.dataframe(
                        result_df,
                        use_container_width=True
                    )

                    # ----------------------------------------
                    # DOWNLOAD EXCEL
                    # ----------------------------------------

                    output = io.BytesIO()

                    with pd.ExcelWriter(
                        output,
                        engine="openpyxl"
                    ) as writer:

                        result_df.to_excel(
                            writer,
                            sheet_name="Predictions",
                            index=False
                        )

                    st.download_button(

                        label="Download Batch Results",

                        data=output.getvalue(),

                        file_name="FL_AOP60_batch_predictions.xlsx",

                        mime=(
                            "application/vnd.openxmlformats-officedocument."
                            "spreadsheetml.sheet"
                        ),

                        use_container_width=True

                    )

            except Exception as e:

                st.error(
                    f"Error reading Excel file: {str(e)}"
                )


# ============================================================
# MANUAL PAGE
# ============================================================

def manual_page():

    show_header()

    st.title("User Manual")

    st.markdown("""
    ## About FL_AOP60_predictor

    FL_AOP60_predictor is a computational platform designed
    for quantitative assessment of the hepatic steatosis potential
    of chemicals using an AOP60 information-guided modelling
    framework.

    AOP60 is associated with activation of the Pregnane X
    Receptor (PXR), an upstream molecular initiating event
    relevant to chemical-induced biological responses.

    ## How to perform prediction

    ### Step 1: Select prediction format

    Select either:

    - Cell-based format
    - Single protein format

    ### Step 2: Select prediction mode

    Two prediction modes are available:

    - Single mode: Prediction of an individual chemical.
    - Batch mode: Simultaneous prediction of multiple chemicals.

    ### Step 3: Provide chemical structure

    For single mode, users can:

    - Draw a chemical structure using the molecular editor.
    - Paste the SMILES notation directly.

    For batch mode, upload an Excel file containing:

    - First column: Chemical ID
    - Second column: SMILES notation

    ### Step 4: Run prediction

    Click the Run Prediction button.

    The application will:

    1. Validate the chemical structure.
    2. Generate 2D molecular descriptors using Mordred.
    3. Select the descriptors required by the chosen model.
    4. Perform quantitative prediction using the
       corresponding pre-trained machine learning model.
    5. The quantitative prediction is also classified into
        toxicity classes (i.e., More Toxic or Less Toxic)
        based on corresponding training set mean.
    6. Applicability domain of the predictions is generated
        using leverage method to determine it's reliability.
    7. SHAP-based local waterfall plot is generated to determine
        feature contribution for the prediction.

    ### Step 5: Download results

    The predicted values can be downloaded in Excel format.

    ## Important considerations

    - Input structures must have valid SMILES representations.
    - The models are applicable within their established
      applicability domains.
    - The predicted values are present in a negative logarithmic scale (i.e., -log10(EC50) in Molar unit).
    - Predictions are computational estimates and should
      not be interpreted as experimental confirmation.
    """)


# ============================================================
# REFERENCE PAGE
# ============================================================

def cite_us():

    show_header()

    st.title("Cite Us")

    st.markdown("""

    1. Pore, S. and Roy, K., Development of AOP-Informed Predictive Models for Screening 
        Chemicals with Metabolic Dysfunction-Associated Steatotic Liver Disease (MASLD) 
        Induction Potential. ACS ES&T Toxicology. https://doi.org/10.1021/acsesttox.6c00050
    
    2. Pore, S. and Roy, K., 2025. Transforming modern drug discovery with machine 
        learning–applications in ligand-based drug design. In Annual Reports in Medicinal 
        Chemistry (Vol. 64, pp. 1-63). Academic Press. https://doi.org/10.1016/bs.armc.2025.08.001

    """)


# ============================================================
# CONTACT PAGE
# ============================================================

def contact_page():

    st.markdown("## 📌 Contact & Support")
    st.write("Get in touch with the development team.")
    col_1, col_2 = st.columns(2)
    with col_1:
        st.markdown("### 👩‍🔬 Principal Investigator")
        st.write("Prof. Kunal Roy")
        st.write("Drug Theoretics and Cheminformatics (DTC) Laboratory")
        st.write("Department of Pharmaceutical Technology")
        st.write("Email: kunal.roy@jadavpuruniversity.in")

    with col_2:
        st.markdown("### 💻 Software Developer")
        st.write("Souvik Pore")
        st.write("Drug Theoretics and Cheminformatics (DTC) Laboratory")
        st.write("Department of Pharmaceutical Technology")
        st.write("Email: souvikpore123@gmail.com")
    
    other_info = [
            ("University",    "Jadavpur University"),
            ("Department",    "Department of Pharmaceutical Technology"),
            ("Address",       "Jadavpur University, Kolkata 700 032, India"),
            ("Website",       "https://sites.google.com/jadavpuruniversity.in/dtc-lab-software/home"),
        ]
    
    for title1, content1 in other_info:
        with st.expander(f"{title1}", expanded=True):
            st.markdown(content1)


# ============================================================
# MAIN APPLICATION
# ============================================================

def main():

    # Sidebar
    with st.sidebar:

        st.markdown("## 🧬 FL_AOP60_predictor")

        st.caption(
            "AOP60-informed prediction of hepatic steatosis"
        )

        st.divider()

        page = st.radio(

            "Navigation",

            [
                "Home",
                "Manual",
                "Cite Us",
                "Contact"
            ],

            index=0

        )

        st.divider()

        st.caption(
            "Molecular descriptors: Mordred"
        )
        st.caption(
                    "Algorithm for cell-based format: Ridge Regression"
        )
        st.caption(
                    "Algorithm for single protein format: Linear SVR"
                )
       

    # Navigation
    if page == "Home":

        home_page()

    elif page == "Manual":

        manual_page()

    elif page == "Cite Us":

        cite_us()

    elif page == "Contact":

        contact_page()


# ============================================================
# RUN APPLICATION
# ============================================================

if __name__ == "__main__":

    main()
