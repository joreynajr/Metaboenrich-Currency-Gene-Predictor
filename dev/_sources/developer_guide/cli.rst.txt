Command-line reference
======================

Every option of ``python -m metaboenrich``, generated from the program's own parser, so it always
matches the installed version. The options most users need are explained in
:doc:`../user_guide/running` and :doc:`../user_guide/input_daa_table`.

.. argparse::
   :module: metaboenrich.__main__
   :func: build_parser
   :prog: python -m metaboenrich
   :nodescription:
