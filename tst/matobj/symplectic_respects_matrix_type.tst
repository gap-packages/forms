#@local q, d, F, P, default, M, filt, form, C, calls, x, G, gens, preserves, preservesUpToScalars
gap> START_TEST("Forms: /matobj/symplectic_respects_matrix_type.tst");
gap> # 'Sp' and 'CSp' with a prescribed form must return a group in the
gap> # representation of the form's Gram matrix, and the group must respect
gap> # that form.  Before, 'Sp' raised '<matobj> * <mat> is not defined' for a
gap> # form given by a matrix object, and 'CSp' returned list matrices.
gap> preserves:= { G, M } -> ForAll( GeneratorsOfGroup( G ),
>        x -> x * M * TransposedMat( x ) = M );;
gap> preservesUpToScalars:= { G, M, F } -> ForAll( GeneratorsOfGroup( G ),
>        x -> ForAny( Elements( F ), s -> not IsZero( s ) and
>                       x * M * TransposedMat( x ) = s * M ) );;
gap> d:= 4;;
gap> for q in [ 2, 5, 9 ] do
>      F:= GF(q);
>      # a fixed base change, so that the form differs from the default one
>      P:= [ [ 1, 1, 0, 0 ], [ 0, 1, 1, 0 ], [ 0, 0, 1, 1 ], [ 0, 0, 0, 1 ] ]
>          * One( F );
>      default:= InvariantBilinearForm( Sp( d, q ) ).matrix;
>      for M in [ P * default * TransposedMat( P ), default ] do
>        M:= Matrix( IsPlistMatrixRep, F, M );
>        form:= BilinearFormByMatrix( M, F );
>        for C in [ Sp, CSp ] do
>          calls:= [ C( form ), C( d, q, form ), C( d, F, form ), C( M ),
>                    C( d, q, M ), C( d, F, M ) ];
>          for G in calls do
>            gens:= GeneratorsOfGroup( G );
>            if not ForAll( gens, IsPlistMatrixRep ) then
>              Print( "wrong representation: ", C, " q = ", q, "\n" );
>            fi;
>            if C = Sp and not ( preserves( G, M ) and
>                 IsPlistMatrixRep( InvariantBilinearForm( G ).matrix ) ) then
>              Print( "wrong form: Sp, q = ", q, "\n" );
>            elif C = CSp and not ( preservesUpToScalars( G, M, F ) and
>                 IsPlistMatrixRep(
>                     InvariantBilinearFormUpToScalars( G ).matrix ) ) then
>              Print( "wrong form: CSp, q = ", q, "\n" );
>            fi;
>          od;
>        od;
>      od;
>    od;
gap> # A form given by list matrices still yields compressed matrices.
gap> q:= 5;; F:= GF(q);;
gap> P:= [ [ 1, 1, 0, 0 ], [ 0, 1, 1, 0 ], [ 0, 0, 1, 1 ], [ 0, 0, 0, 1 ] ]
>        * One( F );;
gap> M:=P * InvariantBilinearForm( Sp( d, q ) ).matrix * TransposedMat( P );;
gap> form:= BilinearFormByMatrix( M, F );;
gap> ConstructingFilter( GeneratorsOfGroup( Sp( form ) )[1] );
<Representation "Is8BitMatrixRep">
gap> ConstructingFilter( GeneratorsOfGroup( CSp( form ) )[1] );
<Representation "Is8BitMatrixRep">
gap> # A representation requested via the 'ConstructingFilter' option wins
gap> # over the representation of the form.
gap> form:= BilinearFormByMatrix( Matrix( IsPlistMatrixRep, F, M ), F );;
gap> ConstructingFilter( GeneratorsOfGroup( Sp( form ) )[1] );
<Representation "IsPlistMatrixRep">
gap> ConstructingFilter( GeneratorsOfGroup(
>        Sp( form : ConstructingFilter:= Is8BitMatrixRep ) )[1] );
<Representation "Is8BitMatrixRep">
gap> ConstructingFilter( GeneratorsOfGroup(
>        CSp( form : ConstructingFilter:= Is8BitMatrixRep ) )[1] );
<Representation "Is8BitMatrixRep">
gap> STOP_TEST("Forms: /matobj/symplectic_respects_matrix_type.tst");
