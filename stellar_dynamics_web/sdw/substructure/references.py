"""Bibliography only: edits here never change a numerical cache key."""
from copy import deepcopy


def ref(authors,year,title,doi,bibcode,role="primary",label=None,url=None):
    return dict(authors=authors,year=year,title=title,doi=doi,ads_bibcode=bibcode,
                url=url or "https://doi.org/"+doi,reference_role=role,
                label=label or f"{authors[0]} et al. ({year})")


REFERENCES={
    "belokurov2018":ref(["Belokurov, V.","Erkal, D.","Evans, N. W.","Koposov, S. E.","Deason, A. J."],2018,
        "Co-formation of the disc and the stellar halo","10.1093/mnras/sty982","2018MNRAS.478..611B",
        label="Belokurov et al. (2018)",url="https://ui.adsabs.harvard.edu/abs/2018MNRAS.478..611B"),
    "li2024":ref(["Li, Z.","Zhao, G.","Zhang, R.","Xue, X.-X.","Chen, Y.","Amarante, J. A. S."],2024,"Exploring the ex-situ components within Gaia DR3",
        "10.1093/mnras/stad3817","2024MNRAS.527.9767L","compilation",label="Li et al. (2024), Table A3"),
    "feuillet2020":ref(["Feuillet, D. K.","Feltzing, S.","Sahlholdt, C. L.","Casagrande, L."],2020,
        "The SkyMapper–Gaia RVS view of the Gaia–Enceladus–Sausage – an investigation of the metallicity and mass of the Milky Way’s last major merger",
        "10.1093/mnras/staa1888","2020MNRAS.497..109F",label="Feuillet et al. (2020)"),
    "wu2022":ref(["Wu, W.","Zhao, G.","Xue, X.-X.","Bird, S. A.","Yang, C."],2022,
        "Contribution of Gaia Sausage to the Galactic Stellar Halo Revealed by K Giants and Blue Horizontal Branch Stars from the Large Sky Area Multi-Object Fiber Spectroscopic Telescope, Sloan Digital Sky Survey, and Gaia",
        "10.3847/1538-4357/ac31ac","2022ApJ...924...23W",label="Wu et al. (2022)"),
    "koppelman2019a":ref(["Koppelman, H. H.","Helmi, A.","Massari, D.","Roelenga, S.","Bastian, U."],2019,
        "Characterization and history of the Helmi streams with Gaia DR2","10.1051/0004-6361/201834769",
        "2019A&A...625A...5K",label="Koppelman et al. (2019a)"),
    "koppelman2019b":ref(["Koppelman, H. H.","Helmi, A.","Massari, D.","Price-Whelan, A. M.","Starkenburg, T. K."],2019,
        "Multiple retrograde substructures in the Galactic halo: A shattered view of Galactic history",
        "10.1051/0004-6361/201936738","2019A&A...631L...9K",label="Koppelman et al. (2019b)"),
    "naidu2020":ref(["Naidu, R. P.","Conroy, C.","Bonaca, A.","et al."],2020,
        "Evidence from the H3 Survey that the Stellar Halo is Entirely Comprised of Substructure",
        "10.3847/1538-4357/abaef4","2020ApJ...901...48N",label="Naidu et al. (2020)"),
    "horta2023":ref(["Horta, D.","et al."],2023,
        "The chemical characterization of halo substructure in the Milky Way based on APOGEE",
        "10.1093/mnras/stac3179","2023MNRAS.520.5671H",label="Horta et al. (2023)"),
    "limberg2024":ref(["Limberg, G.","et al."],2024,
        "Extending the chemical reach of the H3 survey: detailed abundances of the dwarf-galaxy stellar stream Wukong/LMS-1",
        "10.1093/mnras/stae969","2024MNRAS.530.2512L",label="Limberg et al. (2024)"),
    "malhan2022":ref(["Malhan, K."],2022,
        "A New Member of the Milky Way’s Family Tree: Characterizing the Pontus Merger of Our Galaxy",
        "10.3847/2041-8213/ac67da","2022ApJ...930L...9M",label="Malhan (2022)"),
    "malhan_rix2024":ref(["Malhan, K.","Rix, H.-W."],2024,
        "Shiva and Shakti: Presumed Proto-Galactic Fragments in the Inner Milky Way",
        "10.3847/1538-4357/ad1885","2024ApJ...964..104M",label="Malhan & Rix (2024)"),
    "cunningham2023":ref(["Cunningham, E. C.","Hunt, J. A. S.","Price-Whelan, A. M.","et al."],2023,
        "Chemical Cartography of the Sagittarius Stream with Gaia","10.48550/arXiv.2307.08730",
        "2023arXiv230708730C","coordinate_definition",label="Cunningham et al. (2023), §II.1"),
    "vasiliev2021":ref(["Vasiliev, E.","Belokurov, V.","Erkal, D."],2021,
        "Tango for three: Sagittarius, LMC, and the Milky Way","10.1093/mnras/staa3673",
        "2021MNRAS.501.2279V","coordinate_definition",label="Vasiliev et al. (2021)"),
    "beers2014":ref(["Beers, T. C.","Norris, J. E.","Placco, V. M.","Lee, Y. S.","Rossi, S.","Carollo, D.","Masseron, T."],2014,
        "Population Studies. XIII. A New Analysis of the Bidelman–MacConnell Weak-Metal Stars—Confirmation of Metal-Poor Stars in the Thick Disk of the Galaxy",
        "10.1088/0004-637X/794/1/58","2014ApJ...794...58B",label="Beers et al. (2014)"),
    "zhang2024":ref(["Zhang, R.","Matsuno, T.","Li, H.","Aoki, W.","Xue, X.-X.","Suda, T.","Zhao, G.","Chen, Y.",
        "Ishigaki, M. N.","Shi, J.","Xing, Q.","Zhao, J."],2024,
        "Four-hundred Very Metal-poor Stars Studied with LAMOST and Subaru. III. Dynamically Tagged Groups and Chemodynamical Properties",
        "10.3847/1538-4357/ad31a6","2024ApJ...966..174Z",label="Zhang et al. (2024), §4.1.2 / Table C1"),
}


def labels(keys):return "; ".join(REFERENCES[k]["label"] for k in keys)


def criterion_references(criterion):
    return dict(primary_references=[deepcopy(REFERENCES[k]) for k in criterion.primary_references],
                compilation_references=[deepcopy(REFERENCES[k]) for k in criterion.compilation_references])
