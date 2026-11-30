import sys
import tkinter as tk
from pathlib import Path
from oncomutpy.gff_builder import build_reference_jsons
from oncomutpy.gui import OncoMutPyApp
from oncomutpy.web_app import run_web_server

DATA_DIR = Path(__file__).parent / "data"

if __name__ == "__main__":
    if "--build" in sys.argv:
        print("Building GRCh38 reference JSON files...")
        build_reference_jsons(DATA_DIR / "GRCh38_latest_genomic.gff", DATA_DIR)
        print("Done!")
    elif "--web" in sys.argv:
        run_web_server(DATA_DIR, port=8000)
    else:
        root = tk.Tk()
        OncoMutPyApp(root, DATA_DIR)
        root.mainloop()
