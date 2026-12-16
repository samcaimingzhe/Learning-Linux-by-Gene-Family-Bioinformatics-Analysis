**English** | [中文](A_Tutorial_For_Linux_Learning.zh-CN.md)

# A Guide to Gene Family Bioinformatics Analysis — Learning Bioinformatics and Linux from Scratch

Navigation: [Project home](README.md) · [Learning path and chapter index](docs/learning-path.md) · [File descriptions and conventions](docs/usage.md) · [Known issues](docs/known-issues.md)

> Note on this document: the original tutorial content is preserved. Scripts, data and configuration files have been reorganized into folders. The raw download paths below correspond to the reorganized directories and only work once the repository is published on GitHub; for local file locations, see the usage conventions. The old `identification.zip` is kept as is. Before running anything, please read the known issues, especially regarding the download script and the ZIP-deletion behavior of the identification script.

**To my dear fellow students:**

> This tutorial is for first-year graduate students (or final-year undergraduates) who want to learn Linux and entry-level bioinformatics.
>
> You are a senior undergraduate in agriculture or life sciences about to graduate (I know that suffering feeling), and for some reason your thesis supervisor has assigned you a bioinformatics thesis. (I asked for mine myself, but I know many people feel pushed into it.) The title is something like *"Genome-wide identification and expression analysis of the ??? gene family in ??? crops"*. You have no idea what bioinformatics is, you are curious and want to get into it, but you don't know where to start. This tutorial was written for exactly that situation.
>
> Your thesis essentially comes down to finding a set of proteins that someone else has already identified. These proteins are highly similar to each other, and this similarity is not limited to one species; it may be shared across the whole plant kingdom, or even across all of biology. So you need to find out what the sequences of this protein family are, and then, like the prince in *Cinderella* carrying the glass slipper (the reference species' gene family proteins), go around the whole city (all the proteins in your target species' genome) trying the slipper on every person (analysing every candidate) until you find your Cinderella (the gene family proteins in your species). That is the rough first step. After that comes a standardized set of analyses that lead to a formal set of conclusions. Finally, you may need to do a qPCR experiment to verify that the expression of this gene family is regulated by stress or hormones, which means some wet-lab work as well.
>
> There are many tutorials on gene family analysis, but few are Linux-based and comprehensive. Many students want to get started with Linux for bioinformatics, so this tutorial will show you how to run a complete gene family analysis on Linux. It is not only a gene family tutorial, but also an introduction to Linux.

## Overview
Here is what we will learn together:
- How to find suitable files and databases
- How to download and install software on Linux
- Identification of candidate proteins
- Structural analysis of proteins and genes
- Physicochemical property analysis of proteins
- Subcellular localization of proteins
- Collinearity analysis (not yet finished)
- Cis-acting element analysis (not yet finished)
- RNA-seq transcriptome analysis
- Protein–protein interaction analysis (not yet covered)
- AlphaFold-based protein 3D structure prediction (not yet covered)

<a id="data-basics"></a>

# Understanding the Files and Databases We Need
The files we need are essentially plain text files, i.e. `.txt`, the kind you can open with a basic text editor.

**FASTA: a file format dedicated to storing sequences**
- A line starting with `>` is the sequence ID; the lines below it are the sequence.
- One FASTA file can contain one or many sequences. The example below shows protein sequences, but FASTA can also store DNA and RNA sequences. Gene DNA sequences are short, so the files are small. Chromosome-level DNA sequences, however, make very large files.
```
>sp|Q9FGX2|BZIP1_ARATH Basic leucine zipper 1 OS=Arabidopsis thaliana OX=3702 GN=BZIP1 PE=1 SV=1
MANAEKTSSGSDIDEKKRKRKLSNRESARRSRLKKQKLMEDTIHEISSLERRIKENSERC
RAVKQRLDSVETENAGLRSEKIWLSSYVSDLENMIATTSLTLTQSGGGDCVDDQNANAGI
AVGDCRRTPWKLSCGSLQPMASFKT

>sp|Q9SI15|BZIP2_ARATH bZIP transcription factor 2 OS=Arabidopsis thaliana OX=3702 GN=BZIP2 PE=1 SV=1
MASSSSTYRSSSSSDGGNNNPSDSVVTVDERKRKRMLSNRESARRSRMRKQKHVDDLTAQ
INQLSNDNRQILNSLTVTSQLYMKIQAENSVLTAQMEELSTRLQSLNEIVDLVQSNGAGF
GVDQIDGCGFDDRTVGIDGYYDDMNMMSNVNHWGGSVYTNQPIMANDINMY
```

**GFF3: a file format dedicated to storing the chromosomal positions of genes**
- Column 1: chromosome name. Sometimes it is written as 1, 2, 3, 4; sometimes as Chr1, Chr2, ...; sometimes as Scaffold or Contig. The last case usually means the assembly has not reached chromosome level yet. We rarely use Scaffold or Contig entries in analysis, so you should filter them out when choosing a genome at the start.
- Column 3: feature type. Common types include gene, mRNA, CDS, exon, UTR, etc. Normally a gene corresponds to one or more mRNAs, but note that their IDs differ. The same gene can have several mRNAs (transcripts). The first mRNA is the longest splice variant and can be treated as representative of the gene. In the example, the gene is AT1G01010 and its mRNA is AT1G01010.1; there are further shorter variants .2, .3, .4, and so on. For most analyses we just use .1.
- Columns 4–5: start and end positions.
- Column 7: strand (+ or −). Rarely used.
- Column 9: attributes. Usually only the gene ID at the very beginning is used.
```
1	araport11	gene	3631	5899	.	+	.	ID=gene:AT1G01010;Name=NAC001;biotype=protein_coding;description=NAC domain containing protein 1 [Source:NCBI gene (formerly Entrezgene)%3BAcc:839580];gene_id=AT1G01010;logic_name=araport11
1	araport11	mRNA	3631	5899	.	+	.	ID=transcript:AT1G01010.1;Parent=gene:AT1G01010;Name=NAC001-201;biotype=protein_coding;tag=Ensembl_canonical;transcript_id=AT1G01010.1
1	araport11	five_prime_UTR	3631	3759	.	+	.	Parent=transcript:AT1G01010.1
1	araport11	exon	3631	3913	.	+	.	Parent=transcript:AT1G01010.1;Name=AT1G01010.1.exon1;constitutive=1;ensembl_end_phase=1;ensembl_phase=-1;exon_id=AT1G01010.1.exon1;rank=1
1	araport11	CDS	3760	3913	.	+	0	ID=CDS:AT1G01010.1;Parent=transcript:AT1G01010.1;protein_id=AT1G01010.1
```
To make these files easier to use later, we usually rename the original files according to the species and the content, for example the Arabidopsis chromosome genome `ath.chr/ath.fa`, the Arabidopsis proteins `ath.pep/ath.prot`, and the Arabidopsis gene annotation `ath.gff3`. "chr" comes from *chromosome*, "pep" from *peptide*, and "prot" from *protein*. Simple file names make it easier to type paths later on.

## How to Identify Your Gene Family in Your Genome
We need:
- Genome files: chromosome `.fasta`, protein `.fasta`, gene annotation `.gff3`
- Gene family file: the target protein `.fasta`

Which database to use depends on your species:
- For dicots, Arabidopsis is generally used as the reference.
- For monocots, maize, rice, wheat, barley and soybean are used as references.

## Finding the Protein Sequence File for Your Gene Family
We need:
- The protein sequences of this gene family in the reference species' genome, `.fasta`
- The hidden Markov model (HMM) profile file for this gene family, `.hmm` (Profile HMM)

For example, suppose our goal is to find the bZIP proteins in apple. Then we need to find all bZIP protein sequences of Arabidopsis in TAIR.

Taking Arabidopsis (*Arabidopsis thaliana*) as an example, its official database is [The Arabidopsis Information Resource (TAIR)](https://www.arabidopsis.org/) (this website is only fully accessible from a campus network).

Of course, TAIR is not the only protein database. There are many others:
- [UniProt](https://www.uniprot.org/): a protein database that I personally like very much and strongly recommend. Its interface is clean and friendly, and it links to many other databases.
- [RefSeq](https://www.ncbi.nlm.nih.gov/refseq/): the NCBI protein database. Not recommended at the beginning, because it contains redundant sequences.
- [PDB](https://www.rcsb.org/): a protein structure database with crystal structures obtained by experimental labs. Not covered in this tutorial.
- [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/): the AlphaFold protein structure database, which may be used later for predicting protein structures.
> **What "non-redundant" means:** Simply put, a non-redundant database removes highly similar or duplicated entries and keeps only representative sequences. Some popular proteins (such as haemoglobin or insulin) may have been sequenced and uploaded thousands of times under different names, but they are essentially the same protein.

Here is a list of plant genome databases, for convenient downloading of genomes later:
- Ensembl Plants: most plants — https://plants.ensembl.org/index.html
- Phytozome: most plants — https://phytozome-next.jgi.doe.gov/ (this is the one I recommend least, because it requires an account and downloads are slow)
- Genome Database for Rosaceae (GDR): Rosaceae — https://www.rosaceae.org/
- Citrus Genome Database (CGD): *Citrus* — https://www.citrusgenomedb.org/
- Pear Genomic Database (PGDB): *Pyrus* — http://pyrusgdb.sdau.edu.cn/
- GrapeGenomics: Vitaceae — https://www.grapegenomics.com/
- Grapedia: Vitaceae — https://grapedia.org/genomes/
- Rice Genome Annotation Project: rice — https://rice.uga.edu/
- Sol Genomics Network: Solanaceae — https://solgenomics.net/
- International Wheat Genome Sequencing Consortium (IWGSC): wheat — https://www.wheatgenome.org/
- SoyBase: soybean — https://www.soybase.org/
- MaizeGDB: maize — https://www.maizegdb.org/
- COTTONGEN: cotton — https://www.cottongen.org/
- CGD: chrysanthemum — https://cgd.njau.edu.cn
- CuGenDBv2: Cucurbitaceae — http://cucurbitgenomics.org/v2/
- BRAD: Brassicaceae — http://brassicadb.cn/#/

> For very unusual species, check the paper to see where the genome came from, and then search the NCBI databases. Note also that not every genome comes from a public database; some may come from internal sequencing data of a lab.

<a id="case-study"></a>

# Let's Explore the Universe of Gene Families Together!
We use macOS, so we only need the Terminal. I recommend installing [Warp](https://www.warp.dev/).

If you use Windows, install a Linux virtual machine or [WSL (Windows Subsystem for Linux)](https://learn.microsoft.com/en-us/windows/wsl/install).

If you are working on a well-known gene family, such as bZIP, MAPK, MYB, NAC, U-box, WRKY, WOX, and so on, go to the website and click Browse -> Gene Families, or go directly to https://www.arabidopsis.org/browse/gene_family.
But you may also be assigned a less well-known gene family, such as galactosyltransferases (the topic of my own project). What do we do then?

First, look in published papers. If this gene family has been studied in other species, those papers may provide protein sequences from the reference genome (unlikely), or protein IDs (sometimes), and very likely the Pfam accession number.

## Let's Set a Topic First
Suppose your supervisor has assigned you the undergraduate thesis topic *"Analysis of the galactosyltransferase gene family in apple"*. We need to obtain:
- The protein sequences of the Arabidopsis galactosyltransferase gene family: from TAIR or UniProt
- The Pfam accession number of the galactosyltransferase gene family: look it up in papers; you will find _PF01762_
- The apple protein sequence file: there are quite a few options at GDR
- The English name of the enzyme: _Galactosyltransferase_

## How to Find the Pfam Number of a Gene Family
The fastest way is to look at papers. Go to [PubMed](https://pubmed.ncbi.nlm.nih.gov/) and search for *Galactosyltransferase gene family*. You can also search on Bing. Papers are not only found in literature databases; Bing can often find many papers too, and sometimes works even better.
You can also search for *Galactosyltransferase* directly using [Search by text](https://www.ebi.ac.uk/interpro/search/text/) in InterPro. After searching, look at the Source database column and select PFAM to find PF01762.

**Or ask Kimi, Doubao, DeepSeek or Qwen. They might be able to help you find it.**
This is Kimi's answer:

<img width="803" height="548" alt="Image" src="https://github.com/user-attachments/assets/83626c6d-fc34-4a85-9d26-f4c31628879c" />

Another approach works if your teacher has given you some reference proteins. Suppose you have a FASTA sequence called "unknown protein 1". You can paste it into [CD-Search](https://www.ncbi.nlm.nih.gov/Structure/cdd/wrpsb.cgi), choose Pfam under "Search against database", and it will suggest possible Pfam numbers.
<img width="1439" height="792" alt="截屏2026-03-03 上午2 18 13" src="https://github.com/user-attachments/assets/b3d6aa30-d786-4852-a1c4-d412f0b86de8" />

In short, there are many ways to do this.

Once you have the Pfam number, click into its web page, click Profile HMM on the left, and then click Download in the middle. The Profile HMM file will be downloaded as a gzip-compressed archive (`.gz`). You can double-click it to decompress it if you have a suitable archive tool, or you can use the Terminal (I recommend [Warp](https://www.warp.dev/)):

> Now we start learning Linux commands!

```bash
cd ~/Desktop
mkdir -p GeneFamilyAnalysis
cd GeneFamilyAnalysis
mv ~/Downloads/PF01762.hmm.gz ./
gzip -d PF01762.hmm.gz
```
- `cd`: *change directory*. To get to a folder, you need its path.
- `mkdir`: *make directory*, which creates a new folder. Usually `mkdir <folder>` is enough. `-p` prevents an error if the folder already exists.
- `mv`: *move*, which moves a file to another path.
- `gzip`: a tool for compressing files into `.gz` archives. `-d` means decompress, which turns `PF01762.hmm.gz` into `PF01762.hmm`.

If you want to know which folder you are currently in, use `pwd`, which stands for *print working directory*. When you open the Terminal and type it, you will get something like `/Users/YourUserName`, where `YourUserName` is the name of your computer's user account. On a MacBook, it is usually your own name, which you set when you first set up the computer. On Linux the home directory is under `/home`, and on WSL it is also `/home`. `/Users/YourUserName` can be abbreviated as `~/`. This is why we started with `cd ~/Desktop`.

## How to Find the Protein Sequences of the Reference Species' Gene Family
We prefer UniProt. Enter the name of the gene family, then tick *Reviewed (Swiss-Prot)* under Status and *A. thaliana* under Popular organism. Select the first protein, [Q8L7F9](https://www.uniprot.org/uniprotkb/Q8L7F9/entry).

<img width="1440" height="813" alt="Image" src="https://github.com/user-attachments/assets/35ab421b-a6c9-4488-b493-a994d3be361b" />

Why do it this way? As mentioned above, UniProt has the most complete data, is non-redundant, and links to other databases. If you search *Galactosyltransferase* directly in TAIR, you will get no results at all. This is odd, but it is a known quirk of that database. So we have to find one protein in UniProt first and then go deeper.

<img width="1439" height="547" alt="Image" src="https://github.com/user-attachments/assets/fb6a6221-86ce-454b-a0c7-ced1efb366c9" />

If you scroll down to *Names & Taxonomy*, you can see the names of this protein, links to related papers, and so on. The paper links are worth a look. We also notice the *Organism-specific databases* section, which has a TAIR link that takes us there directly (campus network required).

<img width="961" height="105" alt="Image" src="https://github.com/user-attachments/assets/d7210014-2ade-4ab3-97a0-a973c780d431" />

From this we already know the protein is called GALT1, so in TAIR the genes are probably all named starting with GALT. Let's try it.

<img width="1439" height="813" alt="Image" src="https://github.com/user-attachments/assets/3b488d73-3e2e-496f-850e-bc7584f565b5" />

As expected, we get 12 results. From here on we use **AtGALT** as a collective name for the Arabidopsis galactosyltransferases. We click *Select All* to select all 12 AtGALTs and then click *Get Sequence*. Under *Select Option*, choose *Araport11 protein sequences*. This opens a page containing the FASTA sequences of the 12 AtGALT proteins. Select all, copy, and paste them into a new file. Note an academic convention here: protein names are written in regular (upright) font, e.g. AtGALT1, while gene names are written in italics, e.g. *AtGALT1*.
```bash
vim at.galt.pep
```
This opens the file in vim. Press the `i` key to enter *insert* mode; you will see `-- INSERT --` appear at the bottom left of the terminal, meaning you can now type/paste. After pasting the FASTA text, press the `esc` key, then type `:wq`, which means *write and quit*. You have now saved `at.galt.pep`.
The AtGALTs we need are as follows:
```bash
>AT1G08280.1 | Symbols: GALT29A | glycosyltransferase 29A | chr1:2608408-2609604 FORWARD LENGTH=398
MKRSVRPLFSALLFAFFAATLICRVAIRRSSFSFASAIAELGSSGLMTEDIVFNETLLEFAAIDPGEPNFKQEVDLISDYDHTRRSHRRHFSSMSIRPSE
QQRRVSRDIASSSKFPVTLRSSQAYRYWSEFKRNLRLWARRRAYEPNIMLDLIRLVKNPIDVHNGVVSISSERYLSCAVVGNSGTLLNSQYGDLIDKHEI
VIRLNNAKTERFEKKVGSKTNISFINSNILHQCGRRESCYCHPYGETVPIVMYICQPIHVLDYTLCKPSHRAPLLITDPRFDVMCARIVKYYSVKKFLEE
KKAKGFVDWSKDHEGSLFHYSSGMQAVMLAVGICEKVSVFGFGKLNSTKHHYHTNQKAELKLHDYEAEYRLYRDLENSPRAIPFLPKEFKIPLVQVYH*
>AT1G22015.1 | Symbols: GALT8, DD46 |  | chr1:7751225-7753425 REVERSE LENGTH=398
MKHNNKVSKRLTMTWVPLLCISCFFLGAIFTSKLRSASSDSGSQLILQHRRDQELKIVTQDYAHEKKKSQDNDVMEEVLKTHKAIESLDKSVSMLQKQLS
ATHSPQQIVNVSATNSSTEGNQKNKVFMVIGINTAFSSRKRRDSLRETWMPQGEKLEKLEKEKGIVVKFMIGHSSTPNSMLDKEIDSEDAQYNDFFRLDH
VEGYYNLSAKTKSFFSSAVAKWDAEFYVKIDDDVHVNLGTLASTLASHRSKPRVYIGCMKSGPVLTKKTAKYREPEFWKFGEEGNKYFRHATGQIYAISK
DLATYISNNQPILHKYANEDVTLGSWFIGLEVEQIDDRNFCCGTPPDCEMRAEAGEMCVATFDWKCSGVCRSVDRMWMVHVMCGEGSKAVWDANLKLS*
>AT1G26810.1 | Symbols: GALT1 | galactosyltransferase1 | chr1:9286862-9289327 REVERSE LENGTH=643
MKRFYGGLLVVSMCMFLTVYRYVDLNTPVEKPYITAAASVVVTPNTTLPMEWLRITLPDFMKEARNTQEAISGDDIAVVSGLFVEQNVSKEEREPLLTWN
RLESLVDNAQSLVNGVDAIKEAGIVWESLVSAVEAKKLVDVNENQTRKGKEELCPQFLSKMNATEADGSSLKLQIPCGLTQGSSITVIGIPDGLVGSFRI
DLTGQPLPGEPDPPIIVHYNVRLLGDKSTEDPVIVQNSWTASQDWGAEERCPKFDPDMNKKVDDLDECNKMVGGEINRTSSTSLQSNTSRGVPVAREASK
HEKYFPFKQGFLSVATLRVGTEGMQMTVDGKHITSFAFRDTLEPWLVSEIRITGDFRLISILASGLPTSEESEHVVDLEALKSPTLSPLRPLDLVIGVFS
TANNFKRRMAVRRTWMQYDDVRSGRVAVRFFVGLHKSPLVNLELWNEARTYGDVQLMPFVDYYSLISWKTLAICIFGTEVDSAKFIMKTDDDAFVRVDEV
LLSLSMTNNTRGLIYGLINSDSQPIRNPDSKWYISYEEWPEEKYPPWAHGPGYIVSRDIAESVGKLFKEGNLKMFKLEDVAMGIWIAELTKHGLEPHYEN
DGRIISDGCKDGYVVAHYQSPAEMTCLWRKYQETKRSLCCREW*
>AT1G27120.1 | Symbols: GALT4 |  | chr1:9421389-9423910 FORWARD LENGTH=673
MKKSKLDNSSSQIRFGLVQFLLVVLLFYFLCMSFEIPFIFRTGSGSGSDDVSSSSFADALPRPMVVGGGSREANWVVGEEEEADPHRHFKDPGRVQLRLP
ERKMREFKSVSEIFVNESFFDNGGFSDEFSIFHKTAKHAISMGRKMWDGLDSGLIKPDKAPVKTRIEKCPDMVSVSESEFVNRSRILVLPCGLTLGSHIT
VVATPHWAHVEKDGDKTAMVSQFMMELQGLKAVDGEDPPRILHFNPRIKGDWSGRPVIEQNTCYRMQWGSGLRCDGRESSDDEEYVDGEVKCERWKRDDD
DGGNNGDDFDESKKTWWLNRLMGRRKKMITHDWDYPFAEGKLFVLTLRAGMEGYHISVNGRHITSFPYRTGFVLEDATGLAVKGNIDVHSVYAASLPSTN
PSFAPQKHLEMQRIWKAPSLPQKPVELFIGILSAGNHFAERMAVRKSWMQQKLVRSSKVVARFFVALHARKEVNVDLKKEAEYFGDIVIVPYMDHYDLVV
LKTVAICEYGVNTVAAKYVMKCDDDTFVRVDAVIQEAEKVKGRESLYIGNINFNHKPLRTGKWAVTFEEWPEEYYPPYANGPGYILSYDVAKFIVDDFEQ
KRLRLFKMEDVSMGMWVEKFNETRPVAVVHSLKFCQFGCIEDYFTAHYQSPRQMICMWDKLQRLGKPQCCNMR*
>AT1G32930.1 | Symbols: AtGALT31A, GALT31A | glycosyltransferase of CAZY family GT31 A | chr1:11931980-11934399 REVERSE LENGTH=399
MGMGRYQKSATSGVSARWVFVLCISSFLLGVLVVNRLLASFETVDGIERASPEQNDQSRSLNPLVDCESKEGDILSRVSHTHDVIKTLDKTISSLEVELA
TARAARSDGRDGSPAVAKTVADQSKIRPRMFFVMGIMTAFSSRKRRDSIRGTWLPKGDELKRLETEKGIIMRFVIGHSSSPGGVLDHTIEAEEEQHKDFF
RLNHIEGYHELSSKTQIYFSSAVAKWDADFYIKVDDDVHVNLGMLGSTLARHRSKPRVYIGCMKSGPVLAQKGVKYHEPEYWKFGEEGNKYFRHATGQIY
AISKDLATYISVNRQLLHKYANEDVSLGSWFIGLDVEHIDDRSLCCGTPLDCEWKGQAGNPCAASFDWSCSGICKSVDRMLEVHQRCGEGDGAIWHSSF*
>AT1G33430.2 | Symbols: KNS4, UPEX1 | UNEVEN PATTERN OF EXINE1, KAONASHI 4 | chr1:12124438-12126052 REVERSE LENGTH=403
MRAKAASGKAIIVLCLASFLAGSLFMSRTLSRSYIPEEEDHHLTKHLSKHLEIQKDCDEHKRKLIESKSRDIIGEVSRTHQAVKSLERTMSTLEMELAAA
RTSDRSSEFWSERSAKNQSRLQKVFAVIGINTAFSSKKRRDSVRQTWMPTGEKLKKIEKEKGIVVRKFGFLFDRFVIGHSATPGGVLDKAIDEEDSEHKD
FLRLKHIEGYHQLSTKTRLYFSTATAMYDAEFYVKVDDDVHVNLGMLVTTLARYQSRPRIYIGCMKSGPVLSQKGVKYHEPEFWKFGEEGNKYFRHATGQ
IYAISKDLATYISTNQGILHRYANEDVSLGAWMLGLEVEHVDERSMCCGTPPDCQWKAQAGNVCAASFDWSCSGICKSVDRMARVHRACAEGDTPLANFR
FFV*
>AT1G53290.1 | Symbols: GALT9 |  | chr1:19871353-19873251 FORWARD LENGTH=345
MHSPRKLFHARSSLATRRSTALVVLTSLAIGIAGFTFGLAVILIPGLRLTGRNCLTNTPPKTVRVVWDVAGNSNGVVSGEKKRHKVMGFVGIQTGFGSAG
RRRSLRKTWMPSDPEGLRRLEESTGLAIRFMIGKTKSEEKMAQLRREIAEYDDFVLLDIEEEYSKLPYKTLAFFKAAYALYDSEFYVKADDDIYLRPDRL
SLLLAKERSHSQTYLGCLKKGPVFTDPKLKWYEPLSHLLGKEYFLHAYGPIYALSADVVASLVALKNNSFRMFNNEDVTIGAWMLAMNVNHENHHILCEP
ECSPSSVAVWDIPKCSGLCNPEKRMLELHKQESCSKSPTLPSDDE*
>AT1G74800.1 | Symbols: GALT5 | AGP galactosyltransferase5 | chr1:28102221-28104993 REVERSE LENGTH=672
MKKPKLSKVEKIDKIDLFSSLWKQRSVRVIMAIGFLYLVIVSVEIPLVFKSWSSSSVPLDALSRLEKLNNEQEPQVEIIPNPPLEPVSYPVSNPTIVTRT
DLVQNKVREHHRGVLSSLRFDSETFDPSSKDGSVELHKSAKEAWQLGRKLWKELESGRLEKLVEKPEKNKPDSCPHSVSLTGSEFMNRENKLMELPCGLT
LGSHITLVGRPRKAHPKEGDWSKLVSQFVIELQGLKTVEGEDPPRILHFNPRLKGDWSKKPVIEQNSCYRMQWGPAQRCEGWKSRDDEETVDSHVKCEKW
IRDDDNYSEGSRARWWLNRLIGRRKRVKVEWPFPFVEEKLFVLTLSAGLEGYHINVDGKHVTSFPYRTGFTLEDATGLTVNGDIDVHSVFVASLPTSHPS
FAPQRHLELSKRWQAPVVPDGPVEIFIGILSAGNHFSERMAVRKSWMQHVLITSAKVVARFFVALHGRKEVNVELKKEAEYFGDIVLVPYMDSYDLVVLK
TVAICEHGALAFSAKYIMKCDDDTFVKLGAVINEVKKVPEGRSLYIGNMNYYHKPLRGGKWAVTYEEWPEEDYPPYANGPGYVLSSDIARFIVDKFERHK
LRLFKMEDVSVGMWVEHFKNTTNPVDYRHSLRFCQFGCVENYYTAHYQSPRQMICLWDKLLRQNKPECCNMR*
>AT3G06440.1 | Symbols: GALT3 |  | chr3:1972913-1975272 REVERSE LENGTH=619
MKQFMSVVRFKFGFTSVRMRDWSVGVSIMVLTLIFIIRYEQSDHTHTVDDSSIEGESVHEPAKKPHFMTLEDLDYLFSNKSFFGEEEVSNGMLVWSRMRP
FLERPDALPETAQGIEEATLAMKGLVLEINREKRAYSSGMVSKEIRRICPDFVTAFDKDLSGLSHVLLELPCGLIEDSSITLVGIPDEHSSSFQIQLVGS
GLSGETRRPIILRYNVNFSKPSIVQNTWTEKLGWGNEERCQYHGSLKNHLVDELPLCNKQTGRIISEKSSNDDATMELSLSNANFPFLKGSPFTAALWFG
LEGFHMTINGRHETSFAYREKLEPWLVSAVKVSGGLKILSVLATRLPIPDDHASLIIEEKLKAPSLSGTRIELLVGVFSTGNNFKRRMALRRSWMQYEAV
RSGKVAVRFLIGLHTNEKVNLEMWRESKAYGDIQFMPFVDYYGLLSLKTVALCILGTKVIPAKYIMKTDDDAFVRIDELLSSLEERPSSALLYGLISFDS
SPDREQGSKWFIPKEEWPLDSYPPWAHGPGYIISHDIAKFVVKGHRQRDLGLFKLEDVAMGIWIQQFNQTIKRVKYINDKRFHNSDCKSNYILVHYQTPR
LILCLWEKLQKENQSICCE*
>AT4G21060.1 | Symbols: AtGALT2, GALT2 | AGP galactosyltransferase 2 | chr4:11240730-11244860 FORWARD LENGTH=741
MATSRLARFVSEVAPPQFVTVMRRHRAAKQKLDTIKEEENKEDSFNGGMVVMMKTSHQHTLLIFRSCRDLAAIVGFRILLFTGFSGFYLVFLAFKFPHFI
EMVAMLSGDTGLDGALSDTSLDVSLSGSLRNDMLNRKLEDEDHQSGPSTTQKVSPEEKINGSKQIQPLLFRYGRISGEVMRRRNRTIHMSPFERMADEAW
ILGSKAWEDVDKFEVDKINESASIFEGKVESCPSQISMNGDDLNKANRIMLLPCGLAAGSSITILGTPQYAHKESVPQRSRLTRSYGMVLVSQFMVELQG
LKTGDGEYPPKILHLNPRIKGDWNHRPVIEHNTCYRMQWGVAQRCDGTPSKKDADVLVDGFRRCEKWTQNDIIDMVDSKESKTTSWFKRFIGREQKPEVT
WSFPFAEGKVFVLTLRAGIDGFHINVGGRHVSSFPYRPGFTIEDATGLAVTGDVDIHSIHATSLSTSHPSFSPQKAIEFSSEWKAPPLPGTPFRLFMGVL
SATNHFSERMAVRKTWMQHPSIKSSDVVARFFVALNPRKEVNAMLKKEAEYFGDIVILPFMDRYELVVLKTIAICEFGVQNVTAPYIMKCDDDTFIRVES
ILKQIDGVSPEKSLYMGNLNLRHRPLRTGKWTVTWEEWPEAVYPPYANGPGYIISSNIAKYIVSQNSRHKLRLFKMEDVSMGLWVEQFNASMQPVEYSHS
WKFCQYGCTLNYYTAHYQSPSQMMCLWDNLLKGRPQCCNFR*
>AT5G53340.1 | Symbols: GALT7, HPGT1 | hydroxyproline O-galactosyltransferase 1 | chr5:21641045-21643195 REVERSE LENGTH=338
MARKGSSIRLSSSRISTLLLFMFATFASFYVAGRLWQESQTRVHLINELDRVTGQGKSAISVDDTLKIIACREQKKTLAALEMELSSARQEGFVSKSPKL
ADGTETKKRPLVVIGIMTSLGNKKKRDAVRQAWMGTGASLKKLESEKGVIARFVIGRSANKGDSMDKSIDTENSQTDDFIILDDVVEAPEEASKKVKLFF
AYAADRWDAQFYAKAIDNIYVNIDALGTTLAAHLENPRAYIGCMKSGEVFSEPNHKWYEPEWWKFGDKKAYFRHAYGEMYVITHALARFVSINRDILHSY
AHDDVSTGSWFVGLDVKHVDEGKFCCSAWSSEAICAGV*
>AT5G62620.1 | Symbols: GALT6 |  | chr5:25137136-25139764 FORWARD LENGTH=681
MRKPKLSKLERLEKFDIFVSLSKQRSVQILMAVGLLYMLLITFEIPFVFKTGLSSLSQDPLTRPEKHNSQRELQERRAPTRPLKSLLYQESQSESPAQGL
RRRTRILSSLRFDPETFNPSSKDGSVELHKSAKVAWEVGRKIWEELESGKTLKALEKEKKKKIEEHGTNSCSLSVSLTGSDLLKRGNIMELPCGLTLGSH
ITVVGKPRAAHSEKDPKISMLKEGDEAVKVSQFKLELQGLKAVEGEEPPRILHLNPRLKGDWSGKPVIEQNTCYRMQWGSAQRCEGWRSRDDEETVDGQV
KCEKWARDDSITSKEEESSKAASWWLSRLIGRSKKVTVEWPFPFTVDKLFVLTLSAGLEGYHVSVDGKHVTSFPYRTGFTLEDATGLTINGDIDVHSVFA
GSLPTSHPSFSPQRHLELSSNWQAPSLPDEQVDMFIGILSAGNHFAERMAVRRSWMQHKLVKSSKVVARFFVALHSRKEVNVELKKEAEFFGDIVIVPYM
DSYDLVVLKTVAICEYGAHQLAAKFIMKCDDDTFVQVDAVLSEAKKTPTDRSLYIGNINYYHKPLRQGKWSVTYEEWPEEDYPPYANGPGYILSNDISRF
IVKEFEKHKLRMFKMEDVSVGMWVEQFNNGTKPVDYIHSLRFCQFGCIENYLTAHYQSPRQMICLWDKLVLTGKPQCCNMR*
```
## What If You Are Off Campus and Cannot Connect to the Campus Network?
Not on campus, no campus VPN, and you don't want to register on TAIR? There is still a way. Click *Download All* and you will get a TSV file. You can open it in Excel; the second column contains the gene IDs we need.
```bash
AT1G53290
AT1G08280
AT1G74800
AT1G22015
AT5G62620
AT1G27120
AT3G06440
AT1G26810
AT5G53340
AT4G21060
AT1G32930
AT1G33430
```
You can download them via [Sequence Bulk Download](https://v2.arabidopsis.org/tools/bulk/sequences/index.jsp). It will also redirect you to a web page. Copy all the sequences and write them into a new file with `vim`.

<img width="1440" height="705" alt="Image" src="https://github.com/user-attachments/assets/3759b73c-3352-4e17-987d-935caec19ca4" />

So now we have the AtGALT protein file and the PF01762 HMM profile file.

## Downloading the Apple (*Malus domestica*) Genome Files
On [Ensembl Plants](https://plants.ensembl.org/info/data/ftp/index.html), search for *Malus* and filter the results down to the only apple genome. We need the DNA FASTA, the protein FASTA, and the gene set GFF3. When you click through, you will get a page where you can choose the chromosomes. Select *toplevel*, which means all chromosomes are in one file. They also provide individual files for each chromosome.

<img width="1198" height="251" alt="Image" src="https://github.com/user-attachments/assets/777e5fed-3589-4f24-866f-62947d7e2641" />

Alternatively, choosing a suitable genome from [GDR](https://www.rosaceae.org/organism/24348?pane=bio_data_1_rsc_genomes) is also a good option. If a file name contains *haploid* or *diploid*, choose the haploid version. GDR has so many genomes that it can be overwhelming, but picking any one of them will not change the results much.

This time we choose the apple genome file from GDR. (The apple genome from Ensembl Plants causes some problems in later analyses, so we don't use it. I know this because I used it before and found many things that needed adjusting.)
The genome version is (*Malus x domestica* Antonovka 172670-B Whole Genome v1.0 Assembly & Annotation) [https://www.rosaceae.org/Analysis/17808414](https://www.rosaceae.org/Analysis/17808414)
```bash
wget https://www.rosaceae.org/rosaceae_downloads/Malus_x_domestica/Antonovka_172670-B_v1.0/assembly/Antonovka_hapolomeA.fa.gz
wget https://www.rosaceae.org/rosaceae_downloads/Malus_x_domestica/Antonovka_172670-B_v1.0/genes/Antonovka_hapolomeA_pep.fa.gz
wget https://www.rosaceae.org/rosaceae_downloads/Malus_x_domestica/Antonovka_172670-B_v1.0/genes/Antonovka_hapolomeA.gff3.gz
wget https://www.rosaceae.org/rosaceae_downloads/Malus_x_domestica/Antonovka_172670-B_v1.0/genes/Antonovka_hapolomeA_CDS.fa.gz

gzip -d *.gz

mv Antonovka_hapolomeA.gff3 md.gff3
mv Antonovka_hapolomeA.fa md.chr
mv Antonovka_hapolomeA_pep.fa md.pep
mv Antonovka_hapolomeA_CDS.fa md.cds
```
- `wget`: "w" stands for web. It is a local command that downloads files from a link.
- `*`: matches any string of any length, so `gzip -d *.gz` means decompress all files whose names end in `.gz`.
- `mv file1 name2`: renames file1 to name2.

To check your current path, use `pwd`. To see what files are in the current folder, use `ls`, or variants such as `ls -l` or `ls -lah`. To view the contents of a file, use `less md.gff3`, and press `q` to quit.
Now we have all the files needed to identify the gene family proteins. What are we still missing?

<a id="software-setup"></a>

## Software Installation Is a Hurdle
We still need two very important pieces of software:
- `blast`
- `hmmer`

To install these conveniently, there are two methods: the **"one-and-done" method** and the **"by-the-book" method**. We will look at the one-and-done method first, because most software can be installed that way, and then the by-the-book method, because some special software may have to be installed manually.
> **If you have access to your research group's server, it probably already has a huge number of bioinformatics tools installed, and you can skip the software installation step.**

### The One-and-Done Method: Anaconda
We need to download something called Anaconda. You can think of it as a tool through which many pieces of software can be installed. Once it is installed, we can use `conda install` to install the analysis packages we need. If you have learned Python, you are probably familiar with `pip install`; both are used to install packages, and conda can also be used to install Python itself.
You can go to the [Anaconda download site](https://repo.anaconda.com/archive/), which has a huge number of options. Since we are installing it for use in the Terminal, choose a file with the `.sh` extension. There are three options: macOS, Windows and Linux.
Taking macOS as an example, we download and run it:
```bash
wget https://repo.anaconda.com/archive/Anaconda3-2025.12-2-MacOSX-arm64.sh
bash Anaconda3-2025.12-2-MacOSX-arm64.sh
```
- Anaconda is about 880.9 MB, so please be patient.
- `wget` downloads the file.
- `bash` runs a `.sh` file, which is a *shell script*.

After running it, you will see:
```bash
Welcome to Anaconda3 2025.12-2

In order to continue the installation process, please review the license
agreement.
Please, press ENTER to continue
>>> 
```
Hold down the `Enter` key (pressing it twice usually also works) until you see:
```bash
Do you accept the license terms? [yes|no]
>>> 
```
Type `yes`:
```bash
Anaconda3 will now be installed into this location:
/Users/YourUserName/anaconda3

  - Press ENTER to confirm the location
  - Press CTRL-C to abort the installation
  - Or specify a different location below
>>> 
```
Normally you just hold `Enter` here, but you can also install it to another location. For example, I installed mine to an external hard drive at `/Volumes/MyPSD/anaconda3`. After that, we need to run:
```bash
vim ~/.bashrc # On some computers it is ~/.zshrc
export PATH="/Users/YourUserName/anaconda3/bin:$PATH"
conda init
# Restart the terminal
```

Now we can really get into the installation. From here on, we'll refer to Anaconda3 simply as `conda`. First we need to understand a concept called an **environment**. You often hear people say "configure the environment". What does that mean, in plain terms?
The full name is "virtual environment". We can create a new environment and specify its `python` version. The software for one analysis may depend on different versions of `python`: some need `python3`, others need `python2`. So we would need one `python3` virtual environment and one `python2` virtual environment. An environment is like the surroundings that software needs in order to run. If software were a person, the environment would be the library and the playground: you need a playground for play, a library for studying (I know this example is odd). The environment is the condition under which the software runs.

We can create an environment and activate or deactivate it like this (please copy line by line; I mean do not use the "copy" button on the right side!):
```bash
conda create -n env1 python=3.9
conda activate env1
conda deactivte env1
```
- `create`: the command to create a virtual environment.
- `-n`: "name", where `env1` is the environment name, which you can change.
- `python=3.9`: sets the Python version to 3.9 (you can leave it out, and the default version will be used). At the time, my default was `3.13.2`.
- `activate` activates an environment; `deactivate` turns it off.

Some software we use later requires an *Intel (x86)* version of the Python environment. We can create one like this:
```bash
CONDA_SUBDIR=osx-64 conda create -n x86env
conda activate x86env
conda config --env --set subdir osx-64
```
We will use the `x86env` environment to install various pieces of software for analysis. If you see `CondaError: Run 'conda init' before 'conda activate'`, just restart the terminal.
Only at this step do we actually start installing the software we need (whenever you see `Proceed ([y]/n)? `, just type `y`):
```bash
conda install -c bioconda blast
conda install -c bioconda hmmer
```
Done, we have installed them! For more options, see `conda -h` or `conda --help`.
Next, let's look at what the by-the-book method involves.

### The By-the-Book Method: Works for Any Software
#### BLAST+
Go to the [BLAST+ download page](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/):
```bash
wget https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ncbi-blast-2.17.0+-aarch64-macosx.tar.gz
tar -zxvf ncbi-blast-2.17.0+-aarch64-macosx.tar.gz
cd /ncbi-blast-2.17.0+/bin
```
Inside `bin` you will find the programs we need, such as `blastn`, `blastp`, `blastx`, `tblastn`, and so on.
`BLAST` stands for *Basic Local Alignment Search Tool*. Its function is to find the largest similar segments between two sequences. It compares the target sequence with every sequence in a database and, using parameters to filter, picks out the most similar ones. So all of these tools are "BLAST" tools, and their functions can be simply explained as:
- `blastn`: nucleotide query against a nucleotide database
- `blastp`: protein query against a protein database
- `blastx`: nucleotide query translated into protein, then searched against a protein database
- `tblastn`: protein query searched against a nucleotide database translated into protein

What we need for now is `blastp`. You can check its usage with `./ncbi-blast-2.17.0+/bin/blastp -h`. However, typing this long path every time is tedious.
Is there a way to type less? Yes, by setting up a shortcut:
First, run `vim ~/.zshrc` (files whose names begin with a dot are hidden). You will see:
```bash
Swap file "~/.zshrc.swp" already exists!
[O]pen Read-Only, (E)dit anyway, (R)ecover, (D)elete it, (Q)uit, (A)bort: 
```
Type `e`. Then find an empty line. As we mentioned when we learned `vim`, you need to press `i` before typing, and then paste:
```bash
export PATH="/Users/YourUserName/Desktop/GeneFamilyAnalysis/ncbi-blast-2.17.0+/bin:$PATH"
```
> `/Users/YourUserName/Desktop/GeneFamilyAnalysis` is the folder where we ran `wget`. This path is different for everyone, and it is the only part you need to change yourself.

Then type `:wq` to save and quit, and run `source ~/.zshrc`. Now you can use:
```bash
blastp -h
```
#### HMMER
Go to the [HMMER download page](http://hmmer.org/download.html). For installation instructions, see the [Documentation](http://hmmer.org/documentation.html):
```bash
wget http://eddylab.org/software/hmmer/hmmer-3.4.tar.gz
tar -zxvf hmmer-3.4.tar.gz
cd hmmer-3.4
./configure
make
make check
sudo make install
```
I think you can already feel how troublesome the by-the-book method is. It really is troublesome, which is why all the other packages we use will be installed with `conda install -c bioconda <package name>`.

<a id="family-identification"></a>

## Start Identifying the Gene Family Proteins
We start with `hmmer`, because it is the fastest. First check whether `hmmsearch -h` works. I'm not sure why the tool is named this way; different software has different conventions. This one also does not require us to `source ~/.zshrc`.
```bash
hmmsearch --tblout hmm.res PF01762.hmm md.pep
less hmm.res
```
We now see a simple table, and we only need the first column:
```bash
awk '{print $1}' hmm.res | grep -v '#' > hmm.id
```
- `awk`: a tool that processes text column by column.
- `$1`: the first column.
- `|`: the *pipe*, which passes the output of one command to the next. If you have used R, you may have seen `%>%` or `|>`.
- `grep`: a tool that processes text line by line, matching information one line at a time.
- `-v '#'`: does *not* match the `#` symbol, i.e. it filters out comment lines. Remove `-v` if you want to match them instead.
- `>`: redirects output to a file. Without it, the result is printed on screen.

Then we use `blastp`:
```bash
makeblastdb -in md.pep -input_type fasta -parse_seqids -dbtype prot -out md
blastp -task blastp -db md -query ath.galt.pep -evalue 10 -outfmt 6 -out blast.res
awk '{print $2}' blast.res > blast.id1
sort blast.id1 | uniq > blast.id
```
- `-query`: the input file. The word "query" comes up a lot; you can think of it as "Cinderella's glass slipper". Here it is our Arabidopsis GALT protein sequences.
- `-db md`: the database to search. Since we used `-out md` when running `makeblastdb`, the protein database files all have the prefix `md`.
- `-evalue 10`: an E-value threshold of 10. Note that this is not 1e-10; it is simply 10, which is a very common setting. The smaller the E-value, the stricter the filter, and the fewer sequences you get.
- `-outfmt 6`: outputs in tabular format number 6. There are many other formats.
- `sort`: sorts lines.
- `uniq`: removes duplicate lines.

Some students may ask: since we are already using `blastp`, why do we need to specify `-task blastp`? Isn't that redundant? It is a good question, and I wondered about it too. The answer is in `blastp -help`:
```bash
*** General search options
 -task <String, Permissible values: 'blastp' 'blastp-fast' 'blastp-short' >
   Task to execute
   Default = `blastp'
```
If we do not use another variant, the default is `-task blastp`, so you can leave it out. I want you to keep your curiosity even while copying and pasting: when something seems strange, ask why and look for the answer. So some of the parts above can be omitted, since they have default values.
Some students may also ask why `hmm.id` does not need deduplicating but `blastp` results do. The reason is that the same apple protein may be hit by several AtGALTs. Since these are members of a gene family, the proteins are all very similar to each other, so we need to deduplicate.

At this point we have `hmm.id` and `blast.id`. Taking their intersection gives us the **candidate members** of the gene family. Note that we say *candidate* members.
```bash
grep -Fxf blast.id hmm.id > md.id
```
We can now use this list of protein IDs to extract the sequences. We need a new tool called `seqkit`:
```bash
conda install -c bioconda seqkit
seqkit grep -f md.id md.pep -o md.galt.pep
```
If you want to quickly look at the sequence of a single protein, for example ANT15A011410.1, you can use `seqkit grep -p "ANT15A011410.1" md.pep`, which will print it out.
**Congratulations! We have preliminarily screened the candidate GALT proteins of apple!!!**

## Conserved Domain Prediction
Only after this step can we truly confirm that these proteins belong to the gene family, rather than just being candidates. You can use [Batch CD-Search](https://www.ncbi.nlm.nih.gov/Structure/bwrpsb/bwrpsb.cgi) or [SMART](https://smart.embl.de/). However, SMART's web version cannot run batch analyses; you can only check one sequence at a time. They provide a Perl script, but it often throws errors and requires many extra packages to be installed. At this point, it is not necessary to use that script.
Upload `md.galt.pep` and download the results with the default options. The file we will need later is the output, named `hitdata.txt` by default.
<img width="1229" height="659" alt="截屏2026-03-03 上午2 36 06" src="https://github.com/user-attachments/assets/5b0dce1e-d234-4f37-99e8-c4c0d337b23c" />

We notice that Galactosyl_T is clearly the domain we want, but what is PLN03193? It looks important, since every protein has this domain. We can search for it directly on NCBI, [and the result is here](https://www.ncbi.nlm.nih.gov/Structure/cdd/cddsrv.cgi?uid=178735):

It is very reassuring: it is described as "beta-1,3-galactosyltransferase; Provisional", from the article *Identification of a novel group of putative Arabidopsis thaliana beta-(1,3)-galactosyltransferases*, Plant Mol Biol 2008 Sep; 68(1-2):43-59.

**At this point, we can declare that we have found all possible GALT gene family proteins in apple.**

<a id="batch-identification"></a>

## Have You Ever Thought About Writing a Script to Batch-Retrieve GALTs from Different Species?
This is an ambitious idea, and it shows that you are curious about how shell scripts work. Anaconda's installer, after all, is a huge shell script. We will write a very small shell script.
Let's choose 8 species for this: Arabidopsis, apple, pear, orange, grape, strawberry, peach and tomato.
All the files needed are in `identification.zip`. The commands to run are:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/identification.zip
unzip identification.zip
cd identification
bash download_and_process_data.sh
bash extract_family_proteins.sh
```
If you have time, you can use `less <filename>` to see what each file contains.
I recommend running this first and making sure it works, because our next analysis needs the generated `Merged.galt.simplified.pep`.

# Some Reflections
You may ask whether we could have missed something. Yes, that is possible, but such omissions are a structural limitation of the technique.

Let us pause for a moment and think. How do we show that AtGALT and MdGALT belong to the same family? We start from the similarity of protein sequences. What is the logical relationship between sequence similarity and functional similarity? The high-school math concept of necessary and sufficient conditions: which one is it?

**A necessary but not sufficient condition.** Sequences with similar functions usually look alike, but sequences that look alike do not necessarily have the same function.

Could some protein variants have slipped past our screening, quietly performing their biological function? Maybe, perhaps, and the probability is small but not zero. We learned in advanced calculus that "an event with probability zero can still happen". The world is vast, and there will always be things we cannot catch. Bioinformatics is only a set of analytical methods; its purpose is to bring biology the greatest advantage computers offer humans: efficiency.

As you get further along, you will find that you may discover 20 or even 200 potentially valuable proteins. When you run transcriptome analysis and look at expression levels, many of them may show almost no expression. Then you focus on the family members with high expression, and further narrow down the ones with the most analytical value. In the end, you may only target a handful of members for qPCR.

So the family analysis we do is essentially a standardized pipeline. These are just a few small thoughts, and that is enough.

<a id="phylogeny"></a>

# Building a Phylogenetic Tree
We need another program, `clustalw`, which can perform multiple sequence alignment and build phylogenetic trees.
## Multiple Sequence Alignment
```bash
conda install -c bioconda clustalw
mkdir -p phylogeny
cp result/Merged.galt.simplified.pep phylogeny
cd phylogeny
```
`clustalw` works differently from the previous tools; it is not run line by line. Just type `clustalw` and press Enter.
```bash
 **************************************************************
 ******** CLUSTAL 2.1 Multiple Sequence Alignments  ********
 **************************************************************

     1. Sequence Input From Disc
     2. Multiple Alignments
     3. Profile / Structure Alignments
     4. Phylogenetic trees

     S. Execute a system command
     H. HELP
     X. EXIT (leave program)

Your choice: 
```
First choose `1.`, then enter `Merged.galt.simplified.pep`. After pressing Enter you will return to the previous screen. Enter `2.` to get into this screen, then enter `1.`:
```bash
****** MULTIPLE ALIGNMENT MENU ******

    1.  Do complete multiple alignment now Slow/Accurate
    2.  Produce guide tree file only
    3.  Do alignment using old guide tree file

    4.  Toggle Slow/Fast pairwise alignments = SLOW

    5.  Pairwise alignment parameters
    6.  Multiple alignment parameters

    7.  Reset gaps before alignment? = OFF
    8.  Toggle screen display          = ON
    9.  Output format options
    I. Iteration = NONE

    S.  Execute a system command
    H.  HELP
    or press [RETURN] to go back to main menu

Your choice: 
```
Then just keep pressing Enter, and files with default names will be generated. You can also change the file names, for example from `Merged.galt.simplified.dnd` to `xxx.dnd`, but pressing Enter is usually the most convenient:
```bash
Enter a name for the CLUSTAL output file  [result/Merged.galt.simplified.aln]:
Enter a name for the CLUSTAL output file  [result/Merged.galt.simplified.dnd]:
```
## Phylogenetic Tree
When it finishes, type `x` several times to return to the initial screen, then enter `4.` and then `5.`:
```bash
Enter name for bootstrap output file   [Merged.galt.simplified.phb]: 
Enter seed no. for random number generator  (1..1000)    [111]: 79
Enter number of bootstrap trials  (1..10000)    [1000]: 1000
```
You can choose any number you like as the random seed, or just press Enter (default 111). For bootstrapping, 1000 replicates is generally sufficient. The default method is NJ (Neighbor-Joining) tree building. You need to mention this in your thesis.
At this point we have the tree file `Merged.galt.simplified.phb`. We can leave the terminal for now, because it is time to draw the figure.
We need to go to [iTOL (Interactive Tree Of Life)](https://itol.embl.de/).

For the full workflow, see this Bilibili video (in Chinese): [*In 2024, how do you quickly get started with gene family analysis? | Beautifying phylogenetic trees with iTOL*](https://www.bilibili.com/video/BV1va2VYHEre/?spm_id_from=333.1387.homepage.video_card.click).
I made it in 2024, and the tree I used then is different from the one we are making now. So you can try dividing the tree into subfamilies yourself.

<img width="4862" height="4742" alt="orMz5-6sutw2-o-CnvCvLg" src="https://github.com/user-attachments/assets/b3cceea8-e044-4552-a0fb-f21300a97a14" />

First, a quick look at the tree shape. The three red arrows point to sequences that affect the grouping of the tree. Since the ANT-prefixed sequences are apple GALTs, we cannot remove them. Between Soly and Cs, we can remove one of them; preferably remove `Csi09G015180.1`. Also, the `Csi09G023800.1, .2, .3, .4` on the right of this sequence are splice variants of the same gene. We generally keep only the longest one, `Csi09G023800.1`. We mentioned this when introducing GFF3 files.

So we need to extract the sequence IDs from `Merged.galt.simplified.pep`. This step may need manual cleanup, because not all sequence names follow the `.1.2.3.4` pattern.
```bash
grep '>' Merged.galt.simplified.pep | sed 's/>//' > Merged.galt.id
cat Merged.galt.id
```
- `cp`: copy.
- `sed 's/>//'`: replaces the `>` character with nothing on each line.
- `cat`: prints the entire contents of a file.

You will notice that the multiple-splice-variant situation only occurs in *Cs*. Since there are not many sequences, we can delete them manually. Here I provide the cleaned file. You can create a new `Merged.galt.id.1` with `vim`, open it in Excel, or first run `cp Merged.galt.id Merged.galt.id.1` and then delete individual splice variants from it. Making a backup with `cp` every time you modify a file is a habit you should develop:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/data/examples/Merged.galt.id.1
seqkit grep -f Merged.galt.id.1 Merged.galt.simplified.pep -o Merged.galt.simplified.1.pep
clustalw
```
You may also have noticed this message when we ran it earlier:
```bash
The following sequences are too divergent to be aligned:
           Csi05G024070.1 and Csi02G007780.1 (distance 1.11)
           Csi05G024070.1 and Csi02G031570.1 (distance 1.18)
           Csi05G024070.1 and Csi04G026790.1 (distance 1.16)
           Csi05G046350.1 and Csi05G024070.1 (distance 1.11)
           Csi06G001250.1 and Csi05G024070.1 (distance 1.11)
(All distances should be between 0.0 and 1.0)
This may not be fatal but you have been warned!
SUGGESTION: Remove one or more problem sequences and try again
Continue (y/n) ? [y]: 
```
This means that `Csi05G024070.1` is genetically very distant from these sequences. We suggest removing it when building the tree. So we need to stop the program now. The quickest way is to press `Control + C`, then:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/data/examples/Merged.galt.id.2
seqkit grep -f Merged.galt.id.2 Merged.galt.simplified.pep -o Merged.galt.simplified.2.pep
clustalw
```
The result shows that `Csi09G015180.1` has not changed, because removing the other splice variants did not affect it. So we need to keep removing `Csi09G015180.1`, updating the list to `Merged.galt.id.3`:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/data/examples/Merged.galt.id.3
seqkit grep -f Merged.galt.id.3 Merged.galt.simplified.pep -o Merged.galt.simplified.3.pep
clustalw
```
At this point, the phylogenetic tree is built. But our gene names are still very raw, which makes the tree hard to read. Can we rename them?
```bash
cp Merged.galt.id.3 rename.id
```
Open `rename.id` in Excel and, in the second column, give each sequence whatever name you like. Then save it in its original format. You can also directly download the version I prepared:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/data/examples/rename.id
seqkit replace -p "(.+)" -r '{kv}' -k rename.id Merged.galt.simplified.3.pep > renamed.galt.simplified.pep
clustalw
```
Now we can happily draw the figure! Here are some important settings:

**Basic**:
- Branch lengths: select *ignore*

**Advanced**:
- Bootstraps / metadata: select *display*, shown as *text*
- Display range: 7000–1000

<img width="12387" height="10154" alt="7GPIRlRDE0ykL5-xb4-WEA" src="https://github.com/user-attachments/assets/59e63e3b-dd8d-4fad-a362-1ee3ec413b1b" />

Our simple figure looks like this. Based on experience, we consider a bootstrap value above 70% a good, well-supported small branch (cluster). We use this rough guideline, together with the visual shape of the tree, to divide the subfamilies.

<a id="gene-structure"></a>

# Motif, Conserved Domain and Gene Structure Analysis
Let's create a new folder and keep the files of different analyses in separate paths. I will gradually help you build this good habit:
```bash
cd ..
mkdir -p motif_cd_gene
cp phylogeny/renamed.galt.simplified.pep motif_cd_gene
cd motif_cd_gene/
```
## Motif
Installing `meme` may fail with an error, because most installable versions of `meme` require `python=2.7`. You only need to run `conda create -n py2.7 python=2.7`, and then install `meme` in the new environment.
```bash
conda install -c bioconda meme
```
You can run it locally or on the [website](https://meme-suite.org/meme/tools/meme) and download the `meme.xml` file. Afterwards, the files we use for plotting should be saved to a new folder called `plot`. Running locally automatically creates a folder called `meme_out`, where all the results are stored. In addition, we need to run a second phylogenetic tree, but this time only for `Md.GALT.pep`:
```bash
grep 'MdGALT' renamed.galt.simplified.pep | sed 's/>//' > Md.renamed.galt.id
seqkit grep -f Md.renamed.galt.id renamed.galt.simplified.pep -o Md.renamed.galt.pep
meme Md.renamed.galt.pep -protein -nmotifs 10
mkdir plot
mv meme_out/meme.xml Md.renamed.galt.pep plot/
```
## Conserved Domains
Earlier, we predicted conserved domains with Batch CD-Search, but at that time our sequence IDs were still the original ones. Now that we have renamed them, we upload `Md.renamed.galt.pep` again to obtain `hitdata.txt`:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/data/examples/hitdata.txt
mv hitdata.txt plot/
grep '>' plot/hitdata.txt | awk '{print $3 "\t" $6 "\t" $7 "\t" $11}' | sed 's/>//' > cd.info
```
## Gene Structure
The last step is to obtain the gene structures. Pay close attention to this part:
```bash
grep 'ANT' ../phylogeny/Merged.galt.simplified.3.pep | sed 's/>//' > Md.oldname.galt.id
cp ../annotations/md.gff3 ./
grep -w -f Md.oldname.galt.id md.gff3 | sed 's/Parent/ID/'| awk '{sub(/ID=/, "", $9); sub(/;.*/, "", $9); print $1 "\t" $3 "\t" $4 "\t" $5 "\t" $9}' > Md.galt.loc.info
grep 'mRNA' Md.galt.loc.info | awk '{print $3 "\t" $4 "\t" $5}' > Md.galt.mrna.pos
grep 'CDS' Md.galt.loc.info | awk '{print $3 "\t" $4 "\t" $5}' > Md.galt.cds.pos
cp ../phylogeny/rename.id *.pos plot/
```
## Small Apple Phylogenetic Tree
Next, remember to run `clustalw` on `Md.renamed.galt.pep`:
```bash
mv Md.renamed.galt.pep plot/
cd plot/
clustalw
```
## Building Beautiful Structure Figures with R
Now we need R. **Don't know R? No problem, let's learn it together:**
We need to install two things: R and RStudio. RStudio is like a container and R is the engine. R can be used on its own, but RStudio makes programming much more pleasant.
We use the Tsinghua University mirror of CRAN: [macOS](https://mirrors.tuna.tsinghua.edu.cn/CRAN/bin/macosx/), [Windows](https://mirrors.tuna.tsinghua.edu.cn/CRAN/bin/windows/), [Linux](https://mirrors.tuna.tsinghua.edu.cn/CRAN/bin/linux/). Choose the one that suits your system. Then [download RStudio](https://posit.co/downloads/). Run the R installer first, then the RStudio installer. Finally, we use RStudio.

Here is how to get the R scripts we need and run them from the Terminal:
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/scripts/r/cd_motif_gene_1.0.R
Rscript cd_motif_gene_1.0.R
```
The best way is to run them in RStudio:

<img width="1440" height="900" alt="截屏2026-03-04 下午11 02 09" src="https://github.com/user-attachments/assets/db5f90c2-a6e1-401c-9341-863df14ee084" />

This lets us process the code line by line, inspect variables and produce plots. A finished R script can also be run directly from the terminal.

<img width="1440" height="900" alt="截屏2026-03-04 下午11 02 47" src="https://github.com/user-attachments/assets/a82e0c72-aeb8-4aed-8491-b1dd9a8e4343" />

The first section of the script contains a configuration block that you can edit:
- `WIDTH_OF_PLOT`: width of the image
- `HEIGHT_OF_PLOT`: height of the image
- `DPI_OF_PNG`: DPI value of the PNG image
- `PROPORTION_OF_EACH`: the complete figure consists of four parts: tree, motif distribution, conserved domain distribution and gene structure. This setting determines the width proportion of each part
- `FILENAME_PREFIX`: prefix of the output file names
- `MOTIF_FILTER`: choose which motifs to display. Usually you should not discard any motif
- `CD_FILTER`: choose which conserved domain blocks to display. There are usually some domains you don't need, so you can discard them

Regarding domain selection: according to papers on galactosyltransferases, Galactosyl_T is the most important domain. Some proteins also contain DUF4094, but this domain has received little study and is currently considered a conserved domain without a known function. In addition, PLN03193 and PLN03133 are both annotated as beta-1,3-galactosyltransferases in the NCBI CDD database. So in `cd_motif_gene_2.0.R` we perform filtering and then plot.
```bash
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/scripts/r/cd_motif_gene_2.0.R
Rscript cd_motif_gene_2.0.R
```
Running `2.0` will overwrite the results of `1.0`, so please run `1.0` and look at the figures first, then run `2.0`. The output will include:
- `tree_motif_cd_gene.png` and `tree_motif_cd_gene.pdf`
- `motif.png` and `motif.pdf`
- `cd.png` and `cd.pdf`
- `gene.png` and `gene.pdf`

The combined figure has no legend, because including legends in a merged figure looks messy. We merge the parts without legends first, then generate a small figure with only the legend, and finally take a screenshot of the legend. You can assemble the figure in Adobe Illustrator. Microsoft PowerPoint is also a good alternative:
<img width="3900" height="1915" alt="plot" src="https://github.com/user-attachments/assets/3414fb44-66aa-45b9-93d9-1448817dbf4e" />

<a id="protein-properties"></a>

# Physicochemical Property Analysis of Proteins
This is the simplest analysis. You just upload the file to [Expasy ProtParam](https://web.expasy.org/protparam/), download the results, and process them in Excel. The drawback is that you can only upload one sequence at a time. TBtools has a plugin that can run batch predictions, and I assume most people first encountered TBtools.

**Unfortunately**, I did not find a really good tool for this on Linux, so I wrote a Python script myself:
```bash
cd ../.. # Just get back to the GeneFamilyAnalysis folder
pip install BIO
wget https://raw.githubusercontent.com/samcaimingzhe/Learning-Linux-by-Gene-Family-Bioinformatics-Analysis/main/scripts/python/prot_analyzer.py
python3 prot_analyzer.py motif_cd_gene/Md.renamed.galt.pep > protein_report.txt
```
If you get any errors, try switching to a different environment, since it may be related to the Python version.

<a id="localization"></a>

# Subcellular Localization of Proteins
Go to [DeepLoc-2.1](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/) and upload the protein file. You will get a CSV file at the end, which you can open directly in Excel and then select what you need for your thesis.

<a id="cis-elements"></a>

# Cis-Acting Element Analysis (PlantCARE seems to be down recently, so we'll skip it for now)
This has to be done on a website: [PlantCARE](https://bioinformatics.psb.ugent.be/webtools/plantcare/html/) (I'm not sure whether this website is still operating). You need to enter an email address, and the results will be sent to you within a few minutes.
Before that, we need to extract the promoter regions of these genes, i.e. the 2000 bp upstream of the coding region. The software we need is `seqkit`:
```bash
mkdir -p promoter
awk '$3=="mRNA"' annotations/md.gff3 | sed '/A_Un/d' > annotations/md.mrna.gff3
seqkit subseq --gtf annotations/md.mrna.gff3 --up-stream 2000 --only-flank chromosomes/md.chr > promoter/md.promoters.fa
```
Once we have obtained the archive:
```bash

```

<a id="expression"></a>

# RNA-seq Transcriptome Analysis
Generally speaking, the research group needs to apply various treatments to the crop itself, whether gene knockout or chemical treatment. These treatments affect gene transcription, so transcriptome data is usually provided by the research group, typically as an Excel table containing expression data for control and different treatment groups. You can use R to produce a heatmap very quickly. Here we use data from a paper as an example:
- Hadish JA, Hargarten HL, Zhang H, Mattheis JP, Honaas LA, Ficklin SP. Towards identification of postharvest fruit quality transcriptomic markers in Malus domestica. PLoS One. 2024 Mar 6;19(3):e0297015. doi: 10.1371/journal.pone.0297015. Erratum in: PLoS One. 2024 Jun 21;19(6):e0306187. doi: 10.1371/journal.pone.0306187. PMID: 38446822; PMCID: PMC10917293.

In section 2.4 of the paper, we read:
> The 'Golden Delicious' doubled-haploid genome (GDDH13) [38] was downloaded from the Genome Database for Rosaceae (GDR) [39] and used for alignment.

So they used the GDDH13 genome from the GDR database, which we can also download. So, have you thought of a way to convert our gene names into GDDH13 gene names?

We use `blastp` for this:
```bash
wget https://www.rosaceae.org/rosaceae_downloads/Malus_x_domestica/Malus_x_domestica-genome_GDDH13_v1.1/genes/GDDH13_1-1_prot.fasta.gz
gzip -d GDDH13_1-1_prot.fasta.gz

mkdir -p GDDH13
mv GDDH13_1-1_prot.fasta GDDH13/
makeblastdb -in GDDH13/GDDH13_1-1_prot.fasta -input_type fasta -parse_seqids -dbtype prot -out GDDH13/GDDH13
blastp -task blastp -db GDDH13/GDDH13 -query phylogeny/Md.renamed.galt.pep -evalue 10 -outfmt 6 -out GDDH13/blast.res
awk '$3 >= 100' GDDH13/blast.res|sort|wc -l
```
We can only find 16 perfect matches, so we can lower the identity threshold a little and see what happens:
```bash
awk '$3 >= 99' GDDH13/blast.res|sort|wc -l # 27
awk '$3 >= 97' GDDH13/blast.res|sort|wc -l # 31
awk '$3 >= 97' GDDH13/blast.res|sort > GDDH13/md2md.ids.txt
```
We can open `md2md.ids` and carefully select the appropriate IDs. Most have 100% identity, i.e. a perfect match, and some only reach 96–97%, which is still quite good. This is basically the technique you need when you want to reuse transcriptome data from other papers.

```bash
wget https://doi.org/10.1371/journal.pone.0297015.s001
unzip journal.pone.0297015.s001
```
Inside the extracted `Supplemental_File_1` folder there are raw and TPM data. Usually we choose TPM to plot directly. For our purposes, FPKM and TPM make no real difference; either can be used. Then we use R to plot:
```R
tpm = read.csv('Supplemental_File_1/GEM.GEM.TPM.txt',sep = '\t', header = T)
id = read.csv('GDDH13/md2md.ids.txt',sep = '\t', header = F)
names(id) = c('ID','GD_ID')
tpm$GD_ID = row.names(tpm)
id2tpm = merge(id, tpm, by='GD_ID')

library(ggplot2)
library(reshape2)
data <- melt(id2tpm)

ggplot(data, aes(x = variable, y = ID, fill = value)) +
  geom_tile() +
  theme(axis.text.x = element_blank())+
  scale_fill_gradient(low = "white", high = "red") 
```
Looking at the resulting plot, not all genes maintain high expression. Many cells are white, meaning they are barely expressed, but many are red, meaning expression is quite high. If we focus on the clearly red genes, we find that their expression patterns differ: in the same set of samples, some are very high and others very low. As for what the samples actually are, I have not read the paper carefully, so I'm not sure; they may be different developmental stages, or different chemical treatments.

In short, this RNA-seq dataset has far too many samples. We rarely handle so many, so the columns in this figure look very tall and narrow. Usually we might have 5–10 samples, but this dataset seems to have more than 30, which makes each cell in the heatmap look extremely tall and thin. Anyway, this is a very simple way to handle RNA-seq. It is probably the easiest part of the whole workflow, but the real challenge is interpretation, so in practice the difficulty lies in writing the paper.

<a id="collinearity"></a>

# Collinearity Analysis (I haven't finished writing this yet, hehe...)
Here comes the hardest part. It is very demanding on computer hardware, and installation is problematic: you often miss some packages or have the wrong Python version, so it is hard to get everything working with `conda` in one go. Don't worry, though, because I have stepped on all the mines. The `jcvi` tool we need requires `python=2.7`:
```bash
conda create -n py2.7 python=2.7 -y
conda activate py2.7
conda install -c bioconda "decorator<5.0.0" -y
conda install -c bioconda gffread -y
conda install -c bioconda jcvi -y
conda install last -y
```
Suppose we only need to process the apple files. First, we convert the apple `gff3` into `bed`, for example `python3 -m jcvi.formats.gff bed annotations/md.gff -o beds/md.bed`:


<a id="references"></a>

# References

Last but not least, we should cite the papers of these tools (each university has its own citation format; here I give the default PubMed format):

- Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ. Basic local alignment search tool. J Mol Biol. 1990 Oct 5;215(3):403-10. doi: 10.1016/S0022-2836(05)80360-2. PMID: 2231712.
- Eddy SR. Accelerated Profile HMM Searches. PLoS Comput Biol. 2011 Oct;7(10):e1002195. doi: 10.1371/journal.pcbi.1002195. Epub 2011 Oct 20. PMID: 22039361; PMCID: PMC3197634.
- Thompson JD, Higgins DG, Gibson TJ. CLUSTAL W: improving the sensitivity of progressive multiple sequence alignment through sequence weighting, position-specific gap penalties and weight matrix choice. Nucleic Acids Res. 1994 Nov 11;22(22):4673-80. doi: 10.1093/nar/22.22.4673. PMID: 7984417; PMCID: PMC308517.
- Letunic I, Bork P. Interactive Tree of Life (iTOL) v6: recent updates to the phylogenetic tree display and annotation tool. Nucleic Acids Res. 2024 Jul 5;52(W1):W78-W82. doi: 10.1093/nar/gkae268. PMID: 38613393; PMCID: PMC11223838.
- Lescot M, Déhais P, Thijs G, Marchal K, Moreau Y, Van de Peer Y, Rouzé P, Rombauts S. PlantCARE, a database of plant cis-acting regulatory elements and a portal to tools for in silico analysis of promoter sequences. Nucleic Acids Res. 2002 Jan 1;30(1):325-7. doi: 10.1093/nar/30.1.325. PMID: 11752327; PMCID: PMC99092.
- Ødum MT, Teufel F, Thumuluri V, Almagro Armenteros JJ, Johansen AR, Winther O, Nielsen H. DeepLoc 2.1: multi-label membrane protein type prediction using protein language models. Nucleic Acids Res. 2024 Jul 5;52(W1):W215-W220. doi: 10.1093/nar/gkae237. PMID: 38587188; PMCID: PMC11223819.
