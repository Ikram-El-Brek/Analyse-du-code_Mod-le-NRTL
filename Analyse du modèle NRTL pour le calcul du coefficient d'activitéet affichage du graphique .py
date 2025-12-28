import numpy as np #Importe NumPy pour le calcul numérique (Dans ce cas l'exponentielle)
import matplotlib.pyplot as plt #Importe Matplotlib pour la visualisation des données et traçage de graphiques

def nrtl_binary(x1, T, a12, a21, alpha): #Déclaration de la fonction qui calcule les coefficients d’activité pour le Système binaire éthanol(1)-eau(2) avec le modèle NRTL
    """
    Calcul des coefficients d'activité avec le modèle NRTL binaire

    Paramètres
    ----------
    x1 : float ou array
        Fraction molaire du constituant 1 (éthanol)
    T : float
        Température (K)
    a12, a21 : float
        Paramètres d’énergie (K)
    alpha : float
        Paramètre de non-randomness

    Retour
    ------
    gamma1, gamma2 : float ou array
        Coefficients d’activité
    """

    x2 = 1 - x1 #Calcul de la fraction molaire de l'eau car (x₁ + x₂ = 1)

    # Paramètres tau, représentent l’interaction énergétique entre les composants
    tau12 = a12 / T #interaction éthanol sur eau
    tau21 = a21 / T #interaction eau sur éthanol

    # Paramètres G utilisés dans les calculs des coefficients d'activité dans le module NRTL
    G12 = np.exp(-alpha * tau12)
    G21 = np.exp(-alpha * tau21)

    # ln(gamma1) ; Calcul des logarithme naturel de coefficient d'activité de l'éthanol
    term1_gamma1 = tau21 * (G21 / (x1 + x2 * G21))**2
    term2_gamma1 = tau12 * G12 / (x2 + x1 * G12)**2
    ln_gamma1 = x2**2 * (term1_gamma1 + term2_gamma1)

    # ln(gamma2) ; Calcul des logarithme naturel de coefficient d'activité de l'eau
    term1_gamma2 = tau12 * (G12 / (x2 + x1 * G12))**2
    term2_gamma2 = tau21 * G21 / (x1 + x2 * G21)**2
    ln_gamma2 = x1**2 * (term1_gamma2 + term2_gamma2)
    # Calcul des coefficients d'activité en exponentiant les logarithmes naturels 
    gamma1 = np.exp(ln_gamma1)
    gamma2 = np.exp(ln_gamma2)

    return gamma1, gamma2 #Retourne les coefficients d'activité calculés


# Paramètres  NRTL du système éthanol(1)–eau(2)
T = 298.15        # K (25 °C)
a12 = -0.8009      # Paramètre d’énergie (K)
a21 = 1239.5     # Paramètre d’énergie (K)
alpha = 0.3      # Paramètre de non-randomness

# Domaine de composition; création de 100 valeurs différentes allant de 0.001 à 0.999 pour la fraction molaire d'éthanol
x1_range = np.linspace(0.001, 0.999, 100)
#Appel au fonction nrtl_binary pour calculer les coefficients d'activité pour chaque valeur de la fraction molaire d'éthanol
gamma1_vals, gamma2_vals = nrtl_binary(x1_range, T, a12, a21, alpha) 

# Affichage des résultats tabulaires de coefficients d'activité 
print("Résultats NRTL pour Éthanol (1) - Eau (2) à T = 25 °C") #Titre du tableau de résultats 
print("=" * 60) #Ligne de séparation
print(f"{'x_ethanol':<12} {'gamma_ethanol':<18} {'gamma_eau':<18}") #En-têtes des colonnes
print("-" * 60) #Ligne de séparation

for i in [0, 24, 49, 74, 99]: #Affichage des valeurs spécifiques de coefficients d'activité pour certaines fractions molaires d'éthanol
    print(f"{x1_range[i]:<12.3f} {gamma1_vals[i]:<18.4f} {gamma2_vals[i]:<18.4f}") 

# Coefficients à dilution infinie 
gamma1_inf = nrtl_binary(0.001, T, a12, a21, alpha)[0] #Coefficient d'activité de l'éthanol à dilution infinie dans l'eau
gamma2_inf = nrtl_binary(0.999, T, a12, a21, alpha)[1] #Coefficient d'activité de l'eau à dilution infinie dans l'éthanol

print("\nCoefficients à dilution infinie :") #Titre des coefficients à dilution infinie
print(f"gamma1^inf (éthanol dans eau) = {gamma1_inf:.4f}") #Affichage du coefficient d'activité de l'éthanol à dilution infinie
print(f"gamma2^inf (eau dans éthanol) = {gamma2_inf:.4f}") #Affichage du coefficient d'activité de l'eau à dilution infinie

# Graphique 
plt.figure(figsize=(10, 6)) #Définition de la taille de la figure du graphique
plt.plot(x1_range, gamma1_vals, 'b-', linewidth=2, label='γ éthanol') #Tracé du graphique pour le coefficient d'activité de l'éthanol
plt.plot(x1_range, gamma2_vals, 'r-', linewidth=2, label='γ eau') #Tracé du graphique pour le coefficient d'activité de l'eau
plt.axhline(y=1, linestyle='--', alpha=0.4) #Ligne horizontale pointillée à y=1 pour référence
plt.xlabel("Fraction molaire d'éthanol, x₁", fontsize=12) #Etiquette de l'axe des abscisses
plt.ylabel("Coefficient d'activité γ", fontsize=12) #Etiquette de l'axe des ordonnées
plt.title("Coefficients d'activité – Système Éthanol / Eau (NRTL, 25 °C)",
          fontsize=13, fontweight='bold') #Titre du graphique

plt.legend(fontsize=11) #Affichage de la légende du graphique
plt.grid(True, alpha=0.3) #Activation de la grille pour une meilleure lisibilité
plt.xlim(0, 1) #Limites de l'axe des abscisses
plt.ylim(0, max(gamma1_inf, gamma2_inf) * 1.1) #Limites de l'axe des ordonnées

plt.tight_layout() #Ajustement automatique des paramètres de la figure pour une meilleure présentation
plt.savefig("nrtl_ethanol_eau.png", dpi=300, bbox_inches='tight') #Sauvegarde du graphique en tant qu'image PNG avec une résolution de 300 dpi
plt.show() #Affichage du graphique à l'écran