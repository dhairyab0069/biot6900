"""Turn a percent-format script (cells split by '# %%', markdown cells by '# %% [markdown]') into a notebook."""
import sys, nbformat
src = open(sys.argv[1]).read()
nb = nbformat.v4.new_notebook()
for block in src.split("# %%")[1:]:
    if block.startswith(" [markdown]"):
        body = block[len(" [markdown]"):].strip("\n")
        nb.cells.append(nbformat.v4.new_markdown_cell("\n".join(l[2:] if l.startswith("# ") else l.lstrip("#") for l in body.splitlines())))
    else:
        nb.cells.append(nbformat.v4.new_code_cell(block.strip("\n")))
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbformat.write(nb, sys.argv[2])
