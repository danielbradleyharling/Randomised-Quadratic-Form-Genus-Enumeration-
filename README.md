# Randomised Quadratic Form Genus Enumeration & Generation

Taught myself the theory around quadratic form genera and how to enumerate within them via Kneser's p-neighbour method. This repository contains the LaTeX typed documents with my understanding of the subject, along with the produced SageMath code used for experimentation.

# Motivation

Quadratic forms, lattices and the encompassing genera play an important role in computational number theory and in arithmetic geometry. Whilst the underlying theory is well established, it can be quite daunting for a new reader and moreover, there is a lack of computational examples to demonstrate the beauty of Kneser's method. The goal for this project was to teach myself, and hopefully others, the basics of quadratic form enumeration via p-neighbour constructions in an introductory and accessible level suited for those with an undergraduate understanding of mathematics. Plenty of examples, diagrams and code snippets are used through out the documents to aid reader understanding. 

The SageMath file should hopefully provide a small suite of functions for anyone to randomly generate and explore positive definite quadratic form genera and also to see the associated Hecke operators. This file also contains a small experimental function to abuse Kneser's method to make a well structured move to an external genus with some predictable properties.

This was a large independent project undertaken throughout the summer of '26 (a very busy summer for me). It is possible that some mistakes may have been made and if any are found, please do get in touch!


# Files

For any curious reader, below is the recommended reading order.

| File | Description                |
| :-------- | :------------------------- |
| `Basics_of_p_adics.pdf` | An introductory report on the basics of p-adic numbers. This is necessary for some of the proofs and understanding of how p-neighbours work under the hood. |
| `Introduction_to_p_neighbour_graphs.pdf`| The actual introduction to quadratic forms, lattices, genera, p-neighbours and p-neighbour graphs. |
| `genus_experimentation.pdf` | Using the theory, I wrote some SageMath code to perform some experimentation on randomly generating and enumerating quadratic form genera using p-neighbour methods. |
| `genus_exploration.py` | The SageMath (Python) code used throughout this project. |

