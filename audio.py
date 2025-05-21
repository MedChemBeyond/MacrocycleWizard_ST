from gtts import gTTS

text = """

Hello!
Welcome to the Macrocycle Wizard web server.

In this video, I’ll show you how our web server can help you with studies related to macrocyclic compounds.

Our platform offers three main features:

First, the Molecular Descriptor Calculator, or MolD Calculator.
It can compute about 130 different molecular descriptors for macrocyclic compounds.

Second, Scaffold Analysis.
You can analyze the scaffold of a macrocyclic compound, including the macrocycle ring and Murcko scaffolds.
You can also visualize the scaffold and its 2D structure.

Third, the PNG Creator.
This tool lets you create PNG images of macrocyclic compounds in batch.

Let’s start with the MolD Calculator.

First, click “Browse files” in “Upload CSV.” Here we have a sample CSV file called "Test dott CSV"
After uploading your CSV file, you will see a preview of it.

The molecular descriptors are divided into nine groups, from Group A to Group ai. These groups include various types of descriptors, and you can choose which types of descriptors you want to calculate.

Here we use Group A as an example. Click “Calculate.” The results will appear here.

If you want to calculate all molecular descriptors, simply click “I want all,” then click “Calculate.” This process may take a little longer, so please be patient.

Once the calculation is done, you can download the results to your computer.

Now, let’s look at the Scaffold Analysis feature.

Again, upload your CSV file.
Then, click “Analyze Scaffold.”

You will get five kinds of scaffold-related descriptors.


If you want to study a single compound, you can also do that.
Just copy a sample SMILES string and click “Visualize Scaffold.” These include the macrocycle ring, macrocycle peripheral, Murcko scaffold, and generic scaffold.
You will see the original molecule and the five different macrocycle scaffolds.

If you need PNG images of your macrocycles, try the PNG Creator.

Upload your CSV file.
Enter the names of the molecules, and choose a folder name for the PNG files.
Then, click “Generate PNG Files.”

When they are ready, click “Download PNG Files” to save them.

On the About page, you can find detailed descriptions of all the molecular descriptors from Group A to J.

Finally, if you have questions, go to the Contact page to reach us by email.

Thank you for choosing Macrocycle Wizard! Hope you find our Wizard helpful for your research.
"""

tts = gTTS(text=text, lang='en', tld='co.uk')
tts.save("macrocycle_wizard_british_normal.mp3")
