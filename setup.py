from setuptools import setup

with open('README.md', encoding='utf-8') as f:
    long_description = f.read()

setup(name='cisynergy',
      version='2',
      description='Union information I_cup^CI and synergy S^CI of Gomes and Figueiredo (corrected version, arXiv:2403.16575v3)',
      long_description=long_description,
      long_description_content_type='text/markdown',
      author='André F. C. Gomes and Mário A. T. Figueiredo',
      url='https://github.com/andrefcorreiagomes/CIsynergy',
      license='MIT',
      packages=['cisynergy'],
      python_requires='>=3.8',
      install_requires=['dit', 'numpy'],
      extras_require={'examples': ['matplotlib']})
