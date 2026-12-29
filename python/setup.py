import os
from setuptools import Extension, setup
from Cython.Build import cythonize

extensions = [
    Extension ("pyastim",
              ['pyastim.pyx', 'PythonStream.cpp'],
              language = 'c++',
              define_macros = [('ASTIM_LEVELS', os.environ.get('LEVELS', '61'))],
              extra_compile_args = ['-std=c++11'],
              libraries = ['astim'],
              include_dirs = ['../asteroid', '../lib', '../tinyxml2'],
              library_dirs = ['..'],
              extra_link_args = ['-fopenmp'],
              )]

setup(
    name = 'pyastim',
    ext_modules = cythonize(extensions, language_level=3),
    )
