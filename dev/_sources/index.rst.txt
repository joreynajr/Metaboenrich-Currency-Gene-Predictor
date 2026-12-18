MetaboCatalyst documentation
============================

**MetaboCatalyst predicts which enzyme is defective from a metabolomics comparison.**
It takes a differential abundance analysis (DAA) table, with a fold change and a p-value per
metabolite, maps it onto the `Human-GEM <https://github.com/SysBioChalmers/Human-GEM>`_
metabolic network, and ranks every gene by how likely its enzyme is to be the one that is blocked.

It combines two kinds of evidence:

- **Enzyme Function Score (EFS)**, local evidence: a blocked enzyme's substrates pile up and its
  products run low.
- **A steered absorbing walk**, network evidence: the enzymes on the routes from the increased
  metabolites to the decreased ones, avoiding reactions whose EFS says they are blocked.

.. note::

   The Python package and the command are still called ``metaboenrich``, the project's earlier
   name. A rename to ``metabocatalyst`` is on the :doc:`roadmap`.

What do you want to do?
-----------------------

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: Install and run a first analysis
      :link: get_started/index
      :link-type: doc

      Set up MetaboCatalyst and rank genes for the bundled example in a few minutes.

   .. grid-item-card:: Analyse my own comparison
      :link: user_guide/input_daa_table
      :link-type: doc

      Prepare a DAA table, choose the columns and read the ranked genes.

   .. grid-item-card:: Understand the outputs
      :link: user_guide/outputs
      :link-type: doc

      What each file and column means, and how to look at the network in Cytoscape.

   .. grid-item-card:: Use it from Python
      :link: developer_guide/index
      :link-type: doc

      The command-line reference and the Python API of the ``metaboenrich`` package.

.. toctree::
   :maxdepth: 2
   :caption: Get Started
   :hidden:

   get_started/index

.. toctree::
   :maxdepth: 2
   :caption: User Guide
   :hidden:

   user_guide/index

.. toctree::
   :maxdepth: 2
   :caption: Contributor Guide
   :hidden:

   contributor_guide/index

.. toctree::
   :maxdepth: 2
   :caption: Developer Guide
   :hidden:

   developer_guide/index

.. toctree::
   :maxdepth: 1
   :caption: Project
   :hidden:

   roadmap
   releases
   about
