#!/usr/bin/env python

"""The setup script."""

import glob
import os
from setuptools import setup, find_namespace_packages

with open('README.md') as readme_file:
    readme = readme_file.read()

with open('HISTORY.rst') as history_file:
    history = history_file.read()

requirements = [
    'numpy',
    'scipy',
]

test_requirements = [
    'pytest',
]

# Optional: compile C++ pybind11 extensions if pybind11 is available
ext_modules = []
cpp_sources = sorted(glob.glob('vstr/**/*.cpp', recursive=True))
if cpp_sources:
    try:
        from pybind11.setup_helpers import Pybind11Extension, build_ext
        import pybind11

        conda_prefix = os.environ.get('CONDA_PREFIX', '')
        include_dirs = [pybind11.get_include()]
        library_dirs = []
        if conda_prefix:
            include_dirs.append(os.path.join(conda_prefix, 'include'))
            library_dirs.append(os.path.join(conda_prefix, 'lib'))

        for src in cpp_sources:
            mod_name = os.path.splitext(src)[0].replace(os.sep, '.')
            ext_modules.append(
                Pybind11Extension(
                    mod_name,
                    [src],
                    include_dirs=include_dirs,
                    library_dirs=library_dirs,
                    cxx_std=20,
                    extra_compile_args=['-O3', '-fopenmp'],
                    extra_link_args=['-fopenmp'],
                )
            )
        cmdclass = {'build_ext': build_ext}
    except ImportError:
        cmdclass = {}
else:
    cmdclass = {}

setup(
    author="Henry Khoa Tran",
    author_email='hkt2112@columbia.edu',
    python_requires='>=3.10',
    classifiers=[
        'Development Status :: 2 - Pre-Alpha',
        'Intended Audience :: Science/Research',
        'License :: OSI Approved :: MIT License',
        'Natural Language :: English',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.10',
        'Programming Language :: Python :: 3.11',
        'Programming Language :: Python :: 3.12',
    ],
    description="Vibrational structure theory methods based on heat bath CI",
    entry_points={
        'console_scripts': [
            'vstr=vstr.cli:main',
        ],
    },
    ext_modules=ext_modules,
    cmdclass=cmdclass,
    install_requires=requirements,
    license="MIT license",
    long_description=readme + '\n\n' + history,
    include_package_data=True,
    package_data={
        'vstr': [
            '**/*.so',
            '**/*.dat',
            '**/*coeff*',
            '**/*.xyz',
        ],
    },
    keywords='vstr',
    name='vstr',
    packages=find_namespace_packages(include=['vstr', 'vstr.*']),
    test_suite='tests',
    tests_require=test_requirements,
    url='https://github.com/the-hktran/VibrationalStructure',
    version='0.1.0',
    zip_safe=False,
)
