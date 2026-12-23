-- aimant_3anneaux.lua : FEMM 4.2, magnétostatique axisymétrique (r, z en mm)
-- Ouvrir dans FEMM : File > Open Lua Script

-- dossier personnel de Windows (C:\Users\<nom>), toujours accessible en écriture
dossier = "C:/femm_sim/"
if getenv and getenv("USERPROFILE") then dossier = getenv("USERPROFILE") .. "/" end
print("Fichiers ecrits dans : " .. dossier)
Ri = 3; Ro = 20; hc = 16; hs = 16      -- géométrie (mm)
V  = 40                                -- Verdet du TGG à 1064 nm (rad T^-1 m^-1)

newdocument(0)
mi_probdef(0, "millimeters", "axi", 1e-8, 0, 30)
mi_getmaterial("Air")
-- TEST : NdFeB idéal, mu_r = 1  =>  Hc = Br/mu0 = 1034,5 kA/m
mi_addmaterial("NdFeB", 1, 1, 1034507, 0, 0.667, 0, 0, 1, 0, 0, 0)

-- trois anneaux
mi_drawrectangle(Ri, -hc/2, Ro, hc/2)
mi_drawrectangle(Ri, hc/2, Ro, hc/2 + hs)
mi_drawrectangle(Ri, -hc/2 - hs, Ro, -hc/2)

function bloc(r, z, mat, dir)
  mi_addblocklabel(r, z)
  mi_selectlabel(r, z)
  mi_setblockprop(mat, 1, 0, "<None>", dir, 0, 0)
  mi_clearselected()
end
-- direction d'aimantation en axisymétrique : 0 = +r, 90 = +z
bloc((Ri+Ro)/2, 0, "NdFeB", 270)                -- central : -z
bloc((Ri+Ro)/2, -hc/2 - hs/2, "NdFeB", 180)     -- amont : vers l'axe
bloc((Ri+Ro)/2,  hc/2 + hs/2, "NdFeB", 0)       -- aval : vers l'extérieur
bloc(40, 0, "Air", 0)                           -- air (alésage compris)

mi_makeABC(7, 150, 0, 0, 0)                     -- frontière ouverte
mi_zoomnatural()
mi_saveas(dossier .. "aimant_3anneaux_mur1.fem")
mi_analyze(1)
mi_loadsolution()

-- mo_getpointvalues renvoie A, B1, B2, ... ; en axisymétrique B1 = Br, B2 = Bz
function bz_at(r, z)
  local A, br, bz = mo_getpointvalues(r, z)
  return bz
end

-- profil sur l'axe et à r = 2,5 mm
f = openfile(dossier .. "bz_axe_mur1.txt", "w")
write(f, "z_mm\tBz_axe_T\tBz_r2.5_T\n")
for z = -40, 40, 0.5 do
  write(f, z, "\t", bz_at(0, z), "\t", bz_at(2.5, z), "\n")
end
closefile(f)

-- longueur L (centrée) telle que V * int B dz = pi/4 ; profil symétrique supposé
target = 3.14159265 / 4 / V * 1000              -- en T.mm (19,63)
S = 0; z = 0; dz = 0.05; b0 = bz_at(0, 0)
while 2*S < target and z < 15 do
  b1 = bz_at(0, z + dz)
  S = S + 0.5*(b0 + b1)*dz
  b0 = b1; z = z + dz
end
print("[mu_r = 1] Bz(0) = " .. bz_at(0, 0) .. " T   (modele des charges : 1,496 T)")
print("[mu_r = 1] L(45 deg) = " .. 2*z .. " mm   (modele des charges : 12,5 mm)")
