#############################################################################
##
#M  ConformalSymplecticGroupCons( <filt>, <form> )
##
InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for matrix of form",
  [ "IsMatrixGroup and IsFinite", "IsMatrixOrMatrixObj" ],
  { filt, mat } -> ConformalSymplecticGroupCons( filt,
                     BilinearFormByMatrix( mat, BaseDomain( mat ) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for group with form",
  [ "IsMatrixGroup and IsFinite", "IsGroup and HasInvariantBilinearForm" ],
  { filt, G } -> ConformalSymplecticGroupCons( filt,
                   BilinearFormByMatrix(
                     InvariantBilinearForm( G ).matrix,
                     Forms_FieldOfDefinition( InvariantBilinearForm( G ), G ) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for group with form",
  [ "IsMatrixGroup and IsFinite",
    "IsGroup and HasInvariantBilinearFormUpToScalars" ],
  { filt, G } -> ConformalSymplecticGroupCons( filt,
                   BilinearFormByMatrix(
                     InvariantBilinearFormUpToScalars( G ).matrix,
                     Forms_FieldOfDefinition( InvariantBilinearFormUpToScalars( G ), G ) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for form",
  [ "IsMatrixGroup and IsFinite", "IsBilinearForm" ],
  { filt, form } -> ConformalSymplecticGroupCons( filt,
                      NumberRows( form!.matrix ),
                      form!.basefield, form ) );


#############################################################################
##
#M  ConformalSymplecticGroupCons( <filt>, <d>, <q>, <form> )
##
InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field size, matrix of form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsPosInt",
    "IsMatrixOrMatrixObj" ],
  { filt, d, q, mat } -> ConformalSymplecticGroupCons( filt, d, GF(q),
                           BilinearFormByMatrix( mat, GF(q) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field size, group with form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsPosInt",
    "IsGroup and HasInvariantBilinearForm" ],
  { filt, d, q, G } -> ConformalSymplecticGroupCons( filt, d, GF(q),
                         BilinearFormByMatrix(
                           InvariantBilinearForm( G ).matrix, GF(q) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field size, group with form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsPosInt",
    "IsGroup and HasInvariantBilinearFormUpToScalars" ],
  { filt, d, q, G } -> ConformalSymplecticGroupCons( filt, d, GF(q),
                         BilinearFormByMatrix(
                           InvariantBilinearFormUpToScalars( G ).matrix, GF(q) ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field size, form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsPosInt",
    "IsBilinearForm" ],
  { filt, d, q, form } -> ConformalSymplecticGroupCons( filt, d, GF(q), form ) );


#############################################################################
##
#M  ConformalSymplecticGroupCons( <filt>, <d>, <R>, <form> )
##
InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field, matrix of form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsField and IsFinite",
    "IsMatrixOrMatrixObj" ],
  { filt, d, F, form } -> ConformalSymplecticGroupCons( filt, d, F,
                            BilinearFormByMatrix( form, F ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field, group with form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsField and IsFinite",
    "IsGroup and HasInvariantBilinearForm" ],
  { filt, d, F, G } -> ConformalSymplecticGroupCons( filt, d, F,
                         BilinearFormByMatrix(
                           InvariantBilinearForm( G ).matrix, F ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field, group with form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsField and IsFinite",
    "IsGroup and HasInvariantBilinearFormUpToScalars" ],
  { filt, d, F, G } -> ConformalSymplecticGroupCons( filt, d, F,
                         BilinearFormByMatrix(
                           InvariantBilinearFormUpToScalars( G ).matrix, F ) ) );

InstallMethod( ConformalSymplecticGroupCons,
  "matrix group for dimension, finite field, form",
  [ "IsMatrixGroup and IsFinite",
    "IsPosInt",
    "IsField and IsFinite",
    "IsBilinearForm" ],
  function( filt, d, F, form )
  local g, stored, matrix_filt, follow_form, form_matrix, wanted, mat1, mat2,
        mat, matinv, gens, gg;

  # Create the default generators and form.
  g:= ConformalSymplecticGroupCons( filt, d, F );
  stored:= InvariantBilinearFormUpToScalars( g ).matrix;
  matrix_filt:= ConstructingFilter( stored );
  Assert( 1, ForAll( GeneratorsOfGroup( g ),
                     x -> ConstructingFilter( x ) = matrix_filt ) );

  # If the form is given by a matrix object and no representation was
  # requested via the 'ConstructingFilter' option, build the group in the
  # representation of the form's Gram matrix, as for 'GO', 'Sp', etc.
  follow_form:= Forms_IsStrictMatrixObject( form!.matrix ) and
                ValueOption( "ConstructingFilter" ) = fail;
  if follow_form then
    matrix_filt:= form!.matrixfilter;
    stored:= Matrix( matrix_filt, F, stored );
  fi;

  # If the prescribed form fits then just return.
  # Otherwise we do not require that 'form!.matrix' is in 'matrix_filt',
  # only its entries describe the desired form.
  form_matrix:= Matrix( matrix_filt, F, form!.matrix );
  if stored = form_matrix and not follow_form then
    return g;
  fi;

  # Compute a base change matrix.
  # (Check that the canonical forms are equal.)
  wanted:= BilinearFormByMatrix( stored, F );
  mat1:= Matrix( matrix_filt, F, BaseChangeToCanonical( form ) );
  mat2:= Matrix( matrix_filt, F, BaseChangeToCanonical( wanted ) );
  if mat1 * form_matrix * TransposedMat( mat1 ) <>
     mat2 * stored * TransposedMat( mat2 ) then
    Error( "canonical forms of <form> and <wanted> differ" );
  fi;
  mat:= mat2^-1 * mat1;
  matinv:= mat^-1;

  # Create the group w.r.t. the prescribed form.
  gens:= List( GeneratorsOfGroup( g ),
               x -> matinv * Matrix( matrix_filt, F, x ) * mat );
  gg:= GroupWithGenerators( gens );

  UseIsomorphismRelation( g, gg );

  if HasName( g ) then
    SetName( gg, Name( g ) );
  fi;

  SetInvariantBilinearFormUpToScalars( gg,
    rec( matrix:= form_matrix, baseDomain:= F ) );

  if HasIsFullSubgroupGLRespectingBilinearFormUpToScalars( g ) then
    SetIsFullSubgroupGLRespectingBilinearFormUpToScalars( gg,
        IsFullSubgroupGLRespectingBilinearFormUpToScalars( g ) );
  fi;

  return gg;
end );


# #############################################################################
# ##
# ##  The following methods are currently needed to make the code work
# ##  in case one creates groups whose elements are in `IsMatrixObj`.
# ##  Eventually we must support `IsMatrixObj` matrices in form objects.
# ##

# InstallOtherMethod( BilinearFormByMatrix,
#   "for a ffe matrix object and a field",
#   [ "IsMatrixObj and IsFFECollColl", "IsField and IsFinite" ],
#   { m, F } -> BilinearFormByMatrix( Unpack( m ), F ) );

# InstallOtherMethod( BilinearFormByMatrix,
#   "for a ffe matrix object",
#   [ "IsMatrixObj and IsFFECollColl" ],
#   m -> BilinearFormByMatrix( Unpack( m ) ) );

# ## I have also added these as a temporary solution to make the formspace code work, TODO: have forms objects support matrix objects

# InstallOtherMethod( QuadraticFormByMatrix, "for a matrix object and a field",
# [ IsMatrixObj, IsField and IsFinite ],
# function( m, f )
#   return QuadraticFormByMatrix(Unpack(m),f);
# end );

# InstallOtherMethod( HermitianFormByMatrix, "for a matrix object and a field",
# [ IsMatrixObj, IsField and IsFinite ],
# function( m, f )
#   return HermitianFormByMatrix(Unpack(m),f);
# end );


# The following is apparently needed in the tests in `tst/adv/conformal.tst`.
# Strictly speaking, the following is not correct,
# according to the definition of `DegreeFFE`.
# Eventually we should fix the use of `FieldOfMatrixList`
# and `FieldOfMatrixGroup`, then `DegreeFFE` will not be important anymore.
InstallOtherMethod( DegreeFFE,
  [ "IsMatrixObj and IsFFECollColl" ],
  mat -> DegreeOverPrimeField( BaseDomain( mat ) ) );
