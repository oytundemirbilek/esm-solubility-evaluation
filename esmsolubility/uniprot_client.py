"""Module to interact with the UniProt Peptide Search API."""

import time

import requests


class UniProtPeptideSearchClient:
    """Class to interact with the UniProt Peptide Search API."""

    PEPTIDE_SEARCH_URL = "https://peptidesearch.uniprot.org/asyncrest/"

    def submit_peptide_search(self, sequences: list[str]) -> str:
        """Submit a peptide search job to the UniProt Peptide Search API."""
        response = requests.post(
            self.PEPTIDE_SEARCH_URL,
            data={"peps": ",".join(sequences)},
            allow_redirects=False,
            timeout=30,
        )
        response.raise_for_status()
        job_url: str = response.headers["Location"]
        return job_url

    def is_job_finished(self, job_url: str) -> bool:
        """Check if a peptide search job is finished."""
        response = requests.get(job_url, allow_redirects=False, timeout=30)
        response.raise_for_status()
        return response.status_code == 200  # ruff: ignore[magic-value-comparison]

    def check_job_status(self, job_url: str) -> None:
        """Check the status of a peptide search job."""
        while not self.is_job_finished(job_url):
            print("Job is still running. Waiting for 10 seconds...")
            time.sleep(10)

    def get_job_results(self, job_url: str) -> list[str]:
        """Retrieve the results of a peptide search job."""
        self.check_job_status(job_url)
        response = requests.get(job_url, allow_redirects=False, timeout=30)
        response.raise_for_status()
        print(response.content)
        return response.text.strip().split(",")


if __name__ == "__main__":
    import pandas as pd

    BATCH_SIZE = 100
    # Example usage
    test_data_path = "./datasets/deepsol_test_dataset.csv"
    client = UniProtPeptideSearchClient()
    deepsol_test_df = pd.read_csv(test_data_path)
    sequences = deepsol_test_df["seq"].tolist()[:10]
    batch_sequences = [
        sequences[i : i + BATCH_SIZE] for i in range(0, len(sequences), BATCH_SIZE)
    ]
    deepsol_test_df["ACC"] = pd.NA  # Initialize the ACC column with NaN values
    for batch in batch_sequences:
        job_url = client.submit_peptide_search(batch)
        print(f"Job submitted. Check status at: {job_url}")
        results = client.get_job_results(job_url)
        print("Job results:", results)

        print("Updated DataFrame with ACC values:")
        print(deepsol_test_df)
