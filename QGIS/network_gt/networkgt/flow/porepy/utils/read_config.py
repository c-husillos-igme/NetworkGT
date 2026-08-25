import multiprocessing, os, tempfile

def read():
    """Return gmsh config dict.

    config_file.txt is only needed for the subprocess fallback path.
    When the gmsh Python API is available, the path is never used.
    This function therefore returns a best-effort result instead of
    raising FileNotFoundError.
    """
    for folder in ('PorePy', 'porepy'):
        cfg = os.path.join(tempfile.gettempdir(), folder, 'config_file.txt')
        if os.path.exists(cfg):
            with open(cfg) as f:
                gmsh_path = f.read().strip()
            return {
                'gmsh_path': gmsh_path,
                'num_processors': multiprocessing.cpu_count(),
            }
    # No config file found — Python API path will be used; return empty path.
    return {
        'gmsh_path': '',
        'num_processors': multiprocessing.cpu_count(),
    }
