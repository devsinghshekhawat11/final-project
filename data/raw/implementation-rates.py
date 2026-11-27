import pandas as pd

def load_data():
    """
    Load the data
    """
    df = pd.read_excel('analyze.xlsx')
    # Identify non-feature columns
    non_feature_cols = ['Websites', 'Cluster', 'Ranking', 'URL', 'Category']
    factor_columns = [col for col in df.columns if col not in non_feature_cols]
    return df, factor_columns


def calculate_implementation_rates(data, factor_columns):
    results = []
    for factor in factor_columns:
        values = pd.to_numeric(data[factor], errors="coerce")

        full_matches = (values == 3).sum()
        partial_matches = (values == 2).sum()
        non_matches = (values == 1).sum()
        not_applicable = (values == 0).sum()

        denominator = full_matches + partial_matches + non_matches

        if denominator == 0:
            implementation_rate = None
        else:
            implementation_rate = (full_matches + partial_matches) / denominator

        
        results.append({
            "Factor": factor,
            "Full Matches": full_matches,
            "Partial Matches": partial_matches,
            "Non-Matches": non_matches,
            "Not Applicable": not_applicable,
            "Denominator Used": denominator,
            "Implementation Rate (%)": None if implementation_rate is None else round(implementation_rate * 100, 0),
        })
    # Return the data as a DataFrame
    implementation_rates_df = pd.DataFrame(results)
    implementation_rates_df.index.name = "Factor"
    implementation_rates_df.to_excel('implementation-rates.xlsx', index=False)
    print("Implementation rates calculated and exported!")

    
def main():
    df, factor_columns = load_data()
    calculate_implementation_rates(df, factor_columns)


if __name__ == '__main__':
    main()
