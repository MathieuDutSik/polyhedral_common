# The cases of TestArithmetic.g (see there).
return rec(
  # the masses of GENUS_IsometryMass: the lattice isom_lat.txt and the
  # isometry or group file isom_isom.txt
  mass:=[rec(lat:="E8", isom:="refl"),
         rec(lat:="E8", isom:="E8_inv3"),
         rec(lat:="E6", isom:="E6_g24"),
         rec(lat:="det30_L557", isom:="det30_g19"),
         rec(lat:="A6A6", isom:="A6A6_F21"),
         rec(lat:="A4A4A4", isom:="A4A4A4_D5"),
         rec(lat:="qD4x2", isom:="qD4x2_Q8")],
  # the masses of MassAbelianHermitian.h and MassAbelianQuadratic.h, generic
  # in the rational type (GENUS_ComponentMass): the field (abelian_cm or
  # abelian_real), the files tag_gram.txt and tag_omega.txt, n and the
  # generators of H
  abelian_mass:=[rec(field:="abelian_cm", tag:="hab_q7r3", n:="7", H:="1,2,4"),
                 rec(field:="abelian_cm", tag:="hab_s17m2", n:="136", H:="9,19"),
                 rec(field:="abelian_real", tag:="quadm_z7pm2", n:="7", H:="1"),
                 rec(field:="abelian_real", tag:="quad_s2m4", n:="8", H:="7"),
                 rec(field:="abelian_real", tag:="quad_s17s41m3", n:="697", H:="2,21")],
  # the enumerations of GENUS_EnumerateIsometry: the lattice, the
  # isometries and the number of classes
  enumeration:=[rec(lat:="d25", isom:="refl8", classes:="4"),
                rec(lat:="E8E8", isom:="c6", classes:="3"),
                rec(lat:="E6x2", isom:="A2diagx2", classes:="2"),
                rec(lat:="A8", isom:="F21A8", classes:="2"),
                rec(lat:="qD4W2glue", isom:="qD4W2glueQS", classes:="3")]);
