from setuptools import setup

setup(name='cisynergy',
      version='2',
      description='conditional independence synergy measure',
      author='Andre Gomes',
      packages=['cisynergy'],
      install_requires=['dit', 'numpy'],
      extras_require={'examples': ['matplotlib']},
      zip_safe=False)
