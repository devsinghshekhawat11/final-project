# Passkeys in the Wild: A Systematic Study of FIDO2 User Experience Consistency Across Websites
Passkeys have emerged as a phishing-resistant alternative to passwords, yet little is known about how consistently they are implemented across the web. Prior usability research suggests that cross-site inconsistencies increase cognitive load and hinder adoption, as users carry expectations from one website to another. To address this knowledge gap, we conducted a systematic analysis of passkey user experiences across 111 websites using a comparative framework of 28 factors. Cluster analysis reveals that core passkey support is converging, but supporting features remain uneven. 
Future research can use our framework for longitudinal comparisons and studies targeting specific factors of interest.

## Running the analysis scripts

- Python requirement: Python 3.8+ (use `python3`). Using a virtual environment is recommended but optional.

- From the repository root, run the scripts with:

```bash
python3 cluster-analysis.py
python3 euclidean-distance.py
```

- **Dependencies:** This repository includes a `requirements.txt` file at the project root. Install the required packages with:

```bash
python3 -m pip install -r requirements.txt
```


