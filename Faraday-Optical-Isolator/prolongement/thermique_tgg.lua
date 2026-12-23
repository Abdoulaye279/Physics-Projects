-- thermique_tgg.lua : FEMM 4.2, conduction thermique axisymétrique (r, z en mm)
-- Cristal de TGG chauffé par l'absorption d'un faisceau gaussien, barreau refroidi par sa surface.
-- Ouvrir dans FEMM : File > Open Lua Script

dossier = "C:/femm_sim/"
if getenv and getenv("USERPROFILE") then dossier = getenv("USERPROFILE") .. "/" end

P0 = 50; a0 = 0.15; kap = 5          -- W, m^-1, W m^-1 K^-1 (hypothèses de la section 8)
w = 1.5; r0 = w / sqrt(2)            -- rayon 1/e^2 et rayon 1/e en intensité (mm)
Rc = 2.5; L = 13.2                   -- rayon et longueur du cristal (mm)
Tm = 305.15                          -- monture à 32 °C (K)
pi = 3.14159265358979
Ns = 25                              -- couronnes à source uniforme (approximent la gaussienne)
q = a0 * P0                          -- chaleur par unité de longueur (W/m)

-- écart analytique T(0) - T(Rc) = (q / 2 pi kappa) int_0^Rc (1 - exp(-r^2/r0^2)) dr / r
function dT_analytique()
  local n = 4000; local dr = Rc / n; local s = 0
  for i = 0, n - 1 do
    local r = (i + 0.5) * dr
    s = s + (1 - exp(-(r / r0) * (r / r0))) / r * dr
  end
  return q / (2 * pi * kap) * s
end

function cas(nom, k_couche, e)       -- e = épaisseur de l'interface (mm), 0 = contact parfait
  newdocument(2)
  hi_probdef("millimeters", "axi", 1e-8, 1, 30)
  hi_addboundprop("isole", 1, 0, 0, 0, 0, 0)
  hi_addboundprop("monture", 0, Tm, 0, 0, 0, 0)
  for i = 0, Ns - 1 do
    local r1 = Rc * i / Ns; local r2 = Rc * (i + 1) / Ns
    -- source volumique moyenne de la couronne (W/m^3), rayons en m
    local qv = q * (exp(-(r1 / r0) * (r1 / r0)) - exp(-(r2 / r0) * (r2 / r0))) / (pi * (r2 * r2 - r1 * r1) * 1e-6)
    hi_addmaterial("TGG" .. i, kap, kap, qv, 0)
    hi_drawrectangle(r1, 0, r2, L)
    hi_addblocklabel((r1 + r2) / 2, L / 2); hi_selectlabel((r1 + r2) / 2, L / 2)
    hi_setblockprop("TGG" .. i, 1, 0, 0); hi_clearselected()
    hi_selectsegment((r1 + r2) / 2, 0); hi_selectsegment((r1 + r2) / 2, L)
    hi_setsegmentprop("isole", 0, 1, 0, 0, "<None>"); hi_clearselected()
  end
  Rext = Rc
  if e > 0 then                      -- couche d'interface entre cristal et monture
    Rext = Rc + e
    hi_addmaterial("interface", k_couche, k_couche, 0, 0)
    hi_drawrectangle(Rc, 0, Rext, L)
    hi_addblocklabel(Rc + e / 2, L / 2); hi_selectlabel(Rc + e / 2, L / 2)
    hi_setblockprop("interface", 0, e / 2, 0); hi_clearselected()
    hi_selectsegment(Rc + e / 2, 0); hi_selectsegment(Rc + e / 2, L)
    hi_setsegmentprop("isole", 0, 1, 0, 0, "<None>"); hi_clearselected()
  end
  hi_selectsegment(Rext, L / 2)
  hi_setsegmentprop("monture", 0, 1, 0, 0, "<None>"); hi_clearselected()
  hi_zoomnatural()
  hi_saveas(dossier .. "thermique_" .. nom .. ".feh")
  hi_analyze(1)
  hi_loadsolution()

  -- profil radial à mi-longueur et température moyenne vue par le faisceau
  local f = openfile(dossier .. "T_" .. nom .. ".txt", "w")
  write(f, "r_mm\tT_K\n")
  local n = 100; local dr = Rext / n; local sT = 0; local sw = 0
  for i = 0, n - 1 do
    local r = (i + 0.5) * dr
    local T = ho_getpointvalues(r, L / 2)
    write(f, r, "\t", T, "\n")
    local wt = exp(-(r / r0) * (r / r0)) * r
    sT = sT + T * wt; sw = sw + wt
  end
  closefile(f)
  local T0 = ho_getpointvalues(0, L / 2)
  local TRc = ho_getpointvalues(Rc - 1e-4, L / 2)
  local Tb = sT / sw - Tm
  print("[" .. nom .. "] T(0) - T(Rc) = " .. (T0 - TRc) .. " K ; T faisceau - T monture = " .. Tb ..
        " K ; R_th = " .. Tb / (a0 * L * 1e-3 * P0) .. " K/W ; delta = " .. 0.154 * Tb .. " deg")
end

print("Analytique : T(0) - T(Rc) = " .. dT_analytique() .. " K   (0,274 K attendu)")
cas("contact", 0, 0)
cas("indium50um", 82, 0.05)
cas("air20um", 0.026, 0.02)
