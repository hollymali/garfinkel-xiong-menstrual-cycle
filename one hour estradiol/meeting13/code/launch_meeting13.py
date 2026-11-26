"""Open the Meeting 13 explorer."""
import common_paths  # Configure project imports and optional plotting packages.
from parameter_sweep import ParameterExplorer, load_pyplot

if __name__ == "__main__":
    plt = load_pyplot()
    explorer = ParameterExplorer(plt)
    try:
        plt.show()
    finally:
        explorer.close()
