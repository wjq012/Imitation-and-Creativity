import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

# Typography and minus-sign rendering
matplotlib.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False


class ClusterVisualizer:
    def __init__(self, config=None, seed=42):
        default_output_dir = Path(os.getenv("OUTPUT_DIR", "outputs/figures"))
        default_output_dir.mkdir(parents=True, exist_ok=True)

        self.default_config = {
            "font_family": "Arial",
            "dpi": 600,
            "figsize": (9, 8),
            "scatter_colors": ["#ED949A", "#B2A3DD", "#96CCEA", "#FFDD8E"],
            "projection_alpha": 0.3,
            "main_scatter_size": 45,
            "projection_size": 20,
            "view_elev": 33,
            "view_azim": 52,
            "view_roll": -1,
            "output_path": str(default_output_dir / "cluster_3d_final_v3.png"),
        }
        self.config = self.default_config.copy()
        if config:
            self.config.update(config)
        self.rng = np.random.default_rng(seed)
        self.data = None

    def load_data(self, file_path):
        self.data = pd.read_csv(file_path)
        cluster_id_to_name = {
            1: "Creative Adaptors",
            2: "Superficial Imitators",
            3: "Exemplar Reproducers",
            4: "Distant Divergers",
        }
        if "cluster_label" not in self.data.columns:
            self.data["cluster_label"] = self.data["cluster"].map(cluster_id_to_name)
        self.data["cluster_label"] = self.data["cluster_label"].astype(str).str.strip()
        return self.data

    def _add_jitter(self, series, amount=0.1):
        return series + self.rng.uniform(-amount, amount, size=len(series))

    def setup_axes(self, ax, x_range, y_range, z_range):
        ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
        for pane in [ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane]:
            pane.set_edgecolor("black")

        for axis in [ax.xaxis, ax.yaxis, ax.zaxis]:
            axis._axinfo["grid"].update({
                "color": (0.8, 0.8, 0.8, 0.5),
                "linestyle": "--",
                "linewidth": 0.5,
            })

        label_font = {"fontname": "Arial", "fontweight": "bold", "size": 10}
        ax.set_xlabel("Level \n(Imitation/Presence Phase)", labelpad=30, **label_font)
        ax.set_ylabel("Similarity \n(Creation Phase)", labelpad=12, **label_font)
        ax.set_zlabel("Creativity \n(Creation Phase)", labelpad=12, **label_font)

        ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
        ax.set_xticklabels(
            [
                "Stimulus-driven \nContent",
                "Exemplar \nSimplification",
                "Exemplar \nReproduction",
                "Near \nCreative Imitation",
                "Moderate \nCreative Imitation",
                "Far \nCreative Imitation",
                "New Category",
            ],
            fontsize=6,
            fontname="Arial",
            fontweight="bold",
        )

        ax.set_xlim(x_range)
        ax.set_ylim(y_range)
        ax.set_zlim(z_range)

        for tick in ax.get_xticklabels() + ax.get_yticklabels() + ax.get_zticklabels():
            tick.set_fontname("Arial")
            tick.set_fontweight("bold")

    def plot(self, save_path=None):
        fig = plt.figure(figsize=self.config["figsize"])
        ax = fig.add_subplot(111, projection="3d")

        x_range = (-0.8, 6.8)
        y_range = (
            self.data["inside_similarity"].min() - 0.5,
            self.data["inside_similarity"].max() + 0.5,
        )
        z_range = (2.5, 9.5)

        self.setup_axes(ax, x_range, y_range, z_range)

        unique_clusters = sorted(self.data["cluster_label"].unique())
        colors = self.config["scatter_colors"]

        for i, cluster in enumerate(unique_clusters):
            subset = self.data[self.data["cluster_label"] == cluster]
            color = colors[i % len(colors)]

            xj = self._add_jitter(subset["first_distance"], 0.1)
            yj = self._add_jitter(subset["inside_similarity"], 0.15)
            zj = self._add_jitter(subset["creativity"], 0.08)

            # XY projection (floor: z = z_min)
            ax.scatter(
                xj, yj, np.full_like(zj, z_range[0]),
                color=color, s=self.config["projection_size"],
                alpha=self.config["projection_alpha"], edgecolors="none", zorder=1,
            )

            # XZ projection (back wall: y = y_min)
            ax.scatter(
                xj, np.full_like(yj, y_range[0]), zj,
                color=color, s=self.config["projection_size"],
                alpha=self.config["projection_alpha"], edgecolors="none", zorder=1,
            )

            # YZ projection (side wall: x = x_min)
            ax.scatter(
                np.full_like(xj, x_range[0]), yj, zj,
                color=color, s=self.config["projection_size"],
                alpha=self.config["projection_alpha"], edgecolors="none", zorder=1,
            )

            # Main 3D scatter
            ax.scatter(
                xj, yj, zj, color=color, label=cluster,
                s=self.config["main_scatter_size"], alpha=1.0,
                edgecolors="black", linewidth=0.5, zorder=10,
            )

        try:
            ax.view_init(
                elev=self.config["view_elev"],
                azim=self.config["view_azim"],
                roll=self.config["view_roll"],
            )
        except TypeError:
            ax.view_init(elev=self.config["view_elev"], azim=self.config["view_azim"])
            print("Warning: Current Matplotlib version does not support 'roll'.")

        ax.legend(
            loc="upper right",
            bbox_to_anchor=(1.15, 1.0),
            frameon=False,
            prop={"family": "Arial", "weight": "bold", "size": 10},
        )

        plt.title(
            "Cluster Spatial Distribution",
            fontsize=14,
            fontname="Arial",
            fontweight="bold",
            pad=20,
        )

        final_path = Path(save_path if save_path else self.config["output_path"])
        final_path.parent.mkdir(parents=True, exist_ok=True)
        plt.subplots_adjust(left=0.05, right=0.95, bottom=0.10, top=0.90)
        plt.savefig(final_path, dpi=self.config["dpi"])
        plt.show()


if __name__ == "__main__":
    data_file = os.getenv("DATA_FILE", "outputs/cluster_results_for_viz.csv")
    viz = ClusterVisualizer()
    viz.load_data(data_file)
    viz.plot()