import subprocess
import shutil
from pathlib import Path

growth = Path("pyrocov/growth.py")
backup = Path("../data/sensitivity/growth_original.py")
output = Path("../data/sensitivity")

original = backup.read_text()

old = 'rate_scale = pyro.sample("rate_scale", dist.LogNormal(-4, 2))'

assert old in original, "Original prior not found"

try:
    for value, name in [
        (-3, "prior_minus3"),
        (-2, "prior_minus2")
    ]:
        print(f"\nRunning {name}", flush=True)

        new = (
            'rate_scale = pyro.sample('
            f'"rate_scale", dist.LogNormal({value}, 2))'
        )

        growth.write_text(original.replace(old, new))

        subprocess.run(
            ["python", "fit_influenza_pyr0.py"],
            check=True
        )

        shutil.copy2(
            "../data/ontario_pyr0_fit.pt",
            output / f"{name}.pt"
        )

finally:
    shutil.copy2(backup, growth)

print("\nPrior sensitivity analysis completed.")
