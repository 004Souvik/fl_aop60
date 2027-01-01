# FL_AOP60_predictor

### AOP60 Information-Guided Machine Learning Tool for Predicting the Hepatic Steatosis Potential of Chemicals

FL_AOP60_predictor

A machine learning-based computational tool for the rapid screening and prediction of chemical hepatic steatosis potential using an Adverse Outcome Pathway (AOP60)-informed approach.

---

## Overview

**FL_AOP60_predictor** is a Python-based web application developed using Streamlit for the quantitative prediction and computational screening of the hepatic steatosis potential of chemicals.

The application employs an **AOP60 information-guided approach**, incorporating structural and mechanistic information associated with the activation of the Pregnane X Receptor (PXR) to support the assessment of chemical-induced hepatotoxic potential.

The tool is designed to facilitate rapid chemical screening by integrating molecular structure-based descriptor calculation, machine learning-based prediction, and applicability domain assessment within an interactive web interface.

Users can submit a chemical structure using SMILES notation or a molecular structure drawing interface to perform predictions.

## Scientific Background

Adverse Outcome Pathways (AOPs) provide a structured framework for describing the mechanistic relationships between molecular initiating events (MIEs), key events (KEs), and adverse outcomes (AOs).

**AOP60** describes the mechanistic pathway associated with the activation of the Pregnane X Receptor (PXR), which is involved in the regulation of xenobiotic metabolism and associated biological responses.

PXR activation can influence downstream molecular and cellular processes associated with hepatic responses and chemical-induced liver toxicity.

FL_AOP60_predictor adopts an AOP-informed computational strategy to facilitate the identification and screening of chemicals with potential hepatic steatosis effects.

## Key Features

- **AOP60-guided prediction:** Machine learning-based prediction supported by mechanistic information associated with PXR activation.
- **Chemical structure input:** Accepts chemical structures through SMILES notation or a molecular drawing interface.
- **Automated molecular descriptor calculation:** Calculates the required molecular descriptors from the submitted chemical structure.
- **Quantitative prediction:** Provides model-derived predictions of hepatic steatosis potential.
- **Applicability Domain (AD):** Evaluates whether a query chemical falls within the applicability domain of the training dataset.
- **Interactive interface:** Provides an easy-to-use Streamlit-based graphical interface.
- **Prediction visualization:** Presents prediction results in an accessible and interpretable format.

## Application Workflow

The prediction process follows the workflow outlined below:

1. **Chemical structure submission:** The user provides a chemical structure through the molecular input interface.
2. **Structure processing:** The submitted structure is converted into a molecular representation suitable for computational analysis.
3. **Descriptor calculation:** Molecular descriptors are calculated using the integrated descriptor calculation pipeline.
4. **Machine learning prediction:** The calculated descriptors are supplied to the trained predictive model.
5. **Applicability domain assessment:** The structural applicability of the query chemical is evaluated against the model training domain.
6. **Result visualization:** The predicted hepatic syteatosis potential and applicability domain information are displayed through the application interface.

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/USERNAME/FL_AOP60_predictor.git
```

Navigate to the project directory:

```bash
cd FL_AOP60_predictor
```

### 2. Create a virtual environment (recommended)

```bash
python -m venv venv
```

Activate the environment.

**Windows:**

```bash
venv\Scripts\activate
```

**Linux/macOS:**

```bash
source venv/bin/activate
```

### 3. Install dependencies

Install the required Python packages:

```bash
pip install -r requirements.txt
```

## Running the Application

Execute the following command from the project directory:

```bash
streamlit run FL_AOP60_predictor.py
```

The application will open in your default web browser.

If it does not open automatically, navigate to:

```text
http://localhost:8501
```

## How to Use

1. Open the FL_AOP60_predictor application.
2. Navigate to the **Home** section.
3. Enter or draw the chemical structure using the provided molecular structure input interface.
4. Initiate the prediction process.
5. Wait for molecular descriptor calculation and machine learning-based prediction.
6. Review the predicted hepatic steatosis potential and applicability domain assessment.

For detailed instructions, refer to the **Manual** section available within the application.



## Applicability Domain

Applicability domain assessment is an important component of computational toxicity prediction.

It provides an indication of whether a query chemical is structurally represented within the chemical space covered by the training dataset.

Predictions should be interpreted in conjunction with the corresponding applicability domain information.

A prediction outside the applicability domain should be considered less reliable and interpreted with appropriate caution.

## Important Considerations

- The predictions generated by FL_AOP60_predictor are computational estimates based on the underlying training data and predictive models.
- The tool is intended for preliminary chemical screening and research purposes.
- Predictions should not be considered a replacement for experimental toxicological investigations.
- Model predictions should be interpreted alongside applicability domain information.
- AOP-informed predictions provide mechanistic context but do not independently establish a causal relationship between chemical exposure and an adverse outcome.

## Technology Stack

The application utilizes Python-based computational tools and machine learning technologies.

| Component                        | Technology                                 |
| -------------------------------- | ------------------------------------------ |
| Programming language             | Python                                     |
| Web application framework        | Streamlit                                  |
| Molecular structure processing   | RDKit                                      |
| Machine learning                 | Scikit-learn                               |
| Molecular descriptor calculation | Mordred                                    |
| Model interpretation             | SHAP (single mode)                         |
| Data processing                  | Pandas, NumPy                              |

## References


    1. Pore, S. and Roy, K., Development of AOP-Informed Predictive Models for Screening 
        Chemicals with Metabolic Dysfunction-Associated Steatotic Liver Disease (MASLD) 
        Induction Potential. ACS ES&T Toxicology. https://doi.org/10.1021/acsesttox.6c00050
    
    2. Pore, S. and Roy, K., 2025. Transforming modern drug discovery with machine 
        learning–applications in ligand-based drug design. In Annual Reports in Medicinal 
        Chemistry (Vol. 64, pp. 1-63). Academic Press. https://doi.org/10.1016/bs.armc.2025.08.001

## Disclaimer

FL_AOP60_predictor is an academic and research-oriented computational tool developed to support the preliminary screening of chemicals for their potential hepatic steatosis effects.

The output represents model-based predictions and should not be interpreted as definitive evidence of toxicity or safety. The developers do not guarantee the accuracy of predictions for chemicals outside the model's applicability domain.

The application is not intended for regulatory decision-making or clinical use without appropriate independent validation.

## Acknowledgements

This tool has been developed as part of research activities involving machine learning, computational toxicology, quantitative structure–activity relationship (QSAR) modeling, and Adverse Outcome Pathway (AOP)-informed chemical toxicity assessment.

## Contact

For questions, suggestions, collaborations, or technical support, please refer to the contact information provided in the application.


