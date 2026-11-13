import json

# Python script to analyze the results of VQE ansatz comparison experiments that are inside the JSON file
def analyze():
    with open("vqe_ansatz_comparison_results.json", "r") as f:
        data = json.load(f)
        
    print("=== VQE ANSATZ COMPARISON ANALYSIS ===")
    for ansatz, runs in data.items():
        print(f"\n--- {ansatz} ---")
        errors = []
        evals = []
        for run in runs:
            seed = run["seed"]
            best_e = run["best_energy"]
            error_mha = run["error_ha"] * 1000
            total_evals = run["total_evaluations"]
            errors.append(error_mha)
            evals.append(total_evals)
            print(f"  Seed {seed}: Energy = {best_e:.6f} Ha | Error = {error_mha:.3f} mHa | Evals = {total_evals}")
            
        print(f"  -> Average Error: {sum(errors)/len(errors):.3f} mHa")
        print(f"  -> Average Total Evals: {sum(evals)/len(evals):.1f}")

if __name__ == "__main__":
    analyze()