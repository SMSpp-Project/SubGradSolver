/*--------------------------------------------------------------------------*/
/*------------------------------ File test.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of SubGradSolver. Each SubGradSolver of the BlockSolverConfig
 * SGBSCfg.txt, one for each of the rules and of the schemes, solves in turn
 * six small problems whose optimum is known:
 *
 * - P1, the minimization of the convex PolyhedralFunction
 *   \f$ \max\{ | x_1 - 1 | , | x_2 - 2 | \} \f$ on \f$ R^2 \f$, with the
 *   valid lower bound 0, whose optimal value is 0; at each iteration the
 *   handler of eEverykIteration checks that the point and the value that
 *   the SubGradSolver gives inside compute() belong to the same iterate;
 *
 * - P2, the minimization of \f$ \max\{ x_1 , x_2 , - x_1 - x_2 - 3 \} \f$
 *   on \f$ x \geq 0 \f$, whose optimal value is 0 at the origin, on the
 *   boundary of the box;
 *
 * - P3, the maximization of the sum of the linear function
 *   \f$ 0.5 x_1 - 0.5 x_2 \f$ and of the two concave functions
 *   \f$ \min\{ x_1 , 2 - x_1 \} \f$ and \f$ \min\{ 2 x_2 , 3 - x_2 \} \f$,
 *   each in its own sub-Block and depending on one ColVariable only, which
 *   is the structure of a Lagrangian dual; the optimal value is 3. The
 *   coefficient of \f$ x_1 \f$ is then changed to -0.5, which makes it 2,
 *   and \f$ x_2 \f$ is then fixed to 0.5, which makes it 1.25, so that the
 *   Modification are exercised;
 *
 * - P4, the minimization of \f$ \max\{ | x_1 - 1 | , x_2 - 2 , 2 - x_2 \}
 *   \f$ on \f$ R^2 \f$ when \f$ x_2 \f$ is not yet in the function, i.e.,
 *   of \f$ \max\{ | x_1 - 1 | , 2 \} \f$, whose optimal value is 2; then
 *   \f$ x_2 \f$ is added to the PolyhedralFunction, which makes it 0, so
 *   that the addition of Variable to a component is exercised;
 *
 * - P5, P3 to which a third ColVariable \f$ x_3 \geq 0 \f$ is then added,
 *   with coefficient 0 in the linear function and in the first concave one,
 *   which becomes \f$ \min\{ x_1 + 0.5 x_3 , 2 - x_1 - x_3 \} \f$; the
 *   optimum stays 3, at \f$ x_3 = 0 \f$, so that the addition of Variable
 *   to the 0-th component and to a component of a Lagrangian-like
 *   structure is exercised;
 *
 * - P6, the Lagrangian dual of \f$ \min\{ - x_1 - 2 x_2 - 3 x_3 \,:\,
 *   x_1 + x_2 + x_3 \leq 2 \,,\, x \in [ 0 , 1 ]^3 \} \f$, a LagBFunction
 *   whose inner Block is the box, solved by BoxSolver, and whose multiplier
 *   \f$ y_1 \geq 0 \f$ is that of the relaxed constraint; the optimal
 *   value is that of the linear program, -5. Then the constraint
 *   \f$ x_2 + x_3 \leq 1 \f$ is relaxed too, i.e., its pair is added to
 *   the LagBFunction with the multiplier \f$ y_2 \geq 0 \f$, which makes
 *   it -4, so that the addition of multipliers to a LagBFunction is
 *   exercised; the same dual with both constraints from the start, P6ref,
 *   is the reference;
 *
 * - P7, the minimization of \f$ \max\{ - 10^4 x , 10^4 x - 2 \cdot 10^8
 *   \} \f$ on \f$ R \f$ from \f$ x = 0 \f$, where the value is 0, while the
 *   optimal value is \f$ - 10^8 \f$ at \f$ x = 10^4 \f$, and no lower
 *   bound is known; it is solved by the SubGradSolver of SGBSCfg-far.txt:
 *   ColorTV without deflection, whose first steps are tiny but improve the
 *   value, so that the method must not stall, and Polyak (with a constant
 *   \f$ \beta \f$, and from \f$ \beta = 1.99 \f$ halved when the value does
 *   not improve) and FumeroTV, which take the cutoff on the value of a
 *   point as their level; then Polyak halved with the cutoff 10% below the
 *   optimal value and the floor of \f$ \beta \f$ tied to the accuracy
 *   (dblPolyakBetaMin -1). As ColorTV without deflection converges slowly
 *   on the kink once it has reached the scale of the optimum, a
 *   SubGradSolver that does not stop with kOK is only required to be
 *   within 5e-2 of it here, which is far from where it would be if it
 *   stalled at the start.
 *
 * For each SubGradSolver and problem, the value of the point found must be
 * within the relative tolerance 1e-3 of the optimum if the status is kOK,
 * and 1e-2 if it is any other that is not an error (as a subgradient method
 * may well stop far from the optimum), the bounds must be valid, and in P3
 * the dual solution must be available. A table is printed with the values
 * and the statuses. A SubGradSolver that receives the addition of Variable
 * keeps what it knows, the new ones being 0 at all the points known.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Enrico Gorgone \n
 *         Dipartimento di Matematica ed Informatica \n
 *         Universita' di Cagliari \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Enrico Gorgone, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <functional>
#include <iomanip>
#include <iostream>

#include "AbstractBlock.h"
#include "BlockSolverConfig.h"
#include "BoxSolver.h"
#include "FRealObjective.h"
#include "LagBFunction.h"
#include "LinearFunction.h"
#include "OneVarConstraint.h"
#include "PolyhedralFunction.h"

#include "SubGradSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

/*--------------------------------------------------------------------------*/
/*------------------------------ CONSTANTS ---------------------------------*/
/*--------------------------------------------------------------------------*/

// the relative tolerance on the value of a SubGradSolver that claims to have
// found an optimal solution, and of one that has stopped for any other reason
static constexpr double TolOK = 1e-3;
static constexpr double TolStop = 1e-2;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/
// solve block with each of its SubGradSolver and compare with the optimum
// opt; dual says whether the dual solution has to be checked, and tolstop
// is the relative tolerance of a SubGradSolver that has not stopped with kOK;
// if fval is given (the value of the function at the point in the
// ColVariable), the events check that the point and the value given inside
// compute() are those of the same iterate

static bool solve_all( Block * block , const std::string & name ,
		       double opt , bool max , bool dual ,
		       double tolstop = TolStop ,
		       const std::function< double( void ) > & fval = {} )
{
 bool ok = true;
 int i = 0;
 for( auto s : block->get_registered_solvers() ) {
  ++i;
  auto sgs = dynamic_cast< SubGradSolver * >( s );
  if( ! sgs ) {
   std::cout << name << " #" << i << ": not a SubGradSolver" << std::endl;
   ok = false;
   continue;
   }

  // inside compute(), the iterate and its value [see ThinComputeInterface]
  bool it_ok = true;
  int n_it = 0;
  ThinComputeInterface::EventID eid = 0;
  if( fval )
   eid = sgs->set_event_handler( ThinComputeInterface::eEverykIteration ,
				 [ & ]( void ) {
    if( ! sgs->has_var_solution() )
     return( int( ThinComputeInterface::eContinue ) );
    ++n_it;
    sgs->get_var_solution();
    const double vi = sgs->get_var_value();
    if( std::abs( vi - fval() ) > 1e-9 * std::max( 1.0 , std::abs( vi ) ) )
     it_ok = false;
    return( int( ThinComputeInterface::eContinue ) );
    } );

  const int st = sgs->compute( false );
  if( fval )
   sgs->reset_event_handler( ThinComputeInterface::eEverykIteration , eid );
  const double lb = sgs->get_lb();
  const double ub = sgs->get_ub();
  const double v = max ? lb : ub;
  const double tol = ( st == Solver::kOK ? TolOK : tolstop ) *
                     std::max( 1.0 , std::abs( opt ) );

  bool oki = ( ( ( st >= Solver::kOK ) && ( st < Solver::kError ) ) ||
	       ( st == Solver::kLowPrecision ) );
  oki = oki && ( std::abs( v - opt ) <= tol );
  oki = oki && ( lb <= opt + tol ) && ( ub >= opt - tol );
  if( fval && ( ( ! it_ok ) || ( n_it == 0 ) ) ) {
   std::cout << name << " #" << i << ": the iterate inside compute() is "
	     << ( n_it ? "wrong" : "never given" ) << std::endl;
   oki = false;
   }

  if( dual && oki ) {
   oki = sgs->has_dual_solution();
   if( oki ) {
    sgs->get_dual_solution();
    for( SubGradSolver::Index k = 0 ; k < sgs->n_components() ; ++k ) {
     const auto & lc =
      sgs->component( k )->get_important_linearization_coefficients();
     if( ( lc.size() != 1 ) ||
	 ( ! sgs->component( k )->is_linearization_there( lc[ 0 ].first ) ) )
      oki = false;
     }
    }
   }

  std::cout << name << " #" << i << " " << std::setw( 10 )
	    << sgs->get_Stepsize()->classname() << " + " << std::setw( 10 )
	    << ( sgs->get_Deflection() ? sgs->get_Deflection()->classname()
		 : std::string( "none" ) )
	    << ": status " << std::setw( 2 ) << st << ", "
	    << std::setw( 6 ) << sgs->get_elapsed_iterations() << " it, value "
	    << std::scientific << std::setprecision( 6 ) << v << " (opt "
	    << opt << "), bounds [" << lb << " , " << ub << "] "
	    << ( oki ? "OK" : "KO" ) << std::endl;

  ok = ok && oki;
  }

 return( ok );
 }

/*--------------------------------------------------------------------------*/
// register the SubGradSolver of the BlockSolverConfig in file to block

static BlockSolverConfig * configure( Block * block ,
				      const std::string & file = "SGBSCfg.txt" )
{
 auto c = Configuration::deserialize( file );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 if( ! bsc ) {
  delete c;
  throw( std::logic_error( file + " is not a BlockSolverConfig" ) );
  }

 bsc->apply( block );
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
// unregister the SubGradSolver of bsc from block

static void unconfigure( Block * block , BlockSolverConfig * bsc )
{
 bsc->clear();
 bsc->apply( block );
 delete bsc;
 }

/*--------------------------------------------------------------------------*/
// the Lagrangian dual of P6 with the first nrows relaxed constraints: the
// Block of the multipliers, whose Objective is the LagBFunction, and the
// inner Block, the box, solved by BoxSolver

struct LagDual {
 using Index = SubGradSolver::Index;

 AbstractBlock * root;
 std::vector< ColVariable > * y;   ///< the multipliers, in root
 std::vector< ColVariable > * x;   ///< the primal variables, in inner
 std::vector< BoxConstraint > * box;  ///< their bounds, in inner
 AbstractBlock * inner;
 LagBFunction * lbf;
 FRealObjective * iobj;  ///< the Objective of inner
 FRealObjective * robj;

 // the relaxed constraints a_i x + b_i <= 0
 static constexpr double A[ 2 ][ 3 ] = { { 1 , 1 , 1 } , { 0 , 1 , 1 } };
 static constexpr double b[ 2 ] = { -2 , -1 };

 explicit LagDual( Index nrows ) {
  inner = new AbstractBlock();
  x = new std::vector< ColVariable >( 3 );
  inner->add_static_variable( *x , "x" );
  box = new std::vector< BoxConstraint >( 3 );
  inner->add_static_constraint( *box , "box" );
  LinearFunction::v_coeff_pair cp;
  const double c[ 3 ] = { -1 , -2 , -3 };
  for( Index j = 0 ; j < 3 ; ++j ) {
   ( *box )[ j ].set_variable( & ( *x )[ j ] , eNoMod );
   ( *box )[ j ].set_lhs( 0 , eNoMod );
   ( *box )[ j ].set_rhs( 1 , eNoMod );
   cp.push_back( { & ( *x )[ j ] , c[ j ] } );
   }
  iobj = new FRealObjective( inner ,
			     new LinearFunction( std::move( cp ) ) );
  iobj->set_sense( Objective::eMin , eNoMod );
  inner->set_objective( iobj , eNoMod );

  root = new AbstractBlock();
  y = new std::vector< ColVariable >( 2 );
  for( auto & yi : *y )
   yi.is_positive( true , eNoMod );
  root->add_static_variable( *y , "y" );

  lbf = new LagBFunction( inner );
  inner->register_Solver( new BoxSolver() );
  LagBFunction::v_dual_pair dp;
  for( Index i = 0 ; i < nrows ; ++i )
   dp.push_back( pair( i ) );
  lbf->set_dual_pairs( std::move( dp ) );

  robj = new FRealObjective( root , lbf );
  robj->set_sense( Objective::eMax , eNoMod );
  root->set_objective( robj , eNoMod );

  // a valid upper bound, which Polyak and FumeroTV need
  root->set_valid_upper_bound( -3 );
  }

 /// the i-th relaxed constraint, with y_i as multiplier
 LagBFunction::dual_pair pair( Index i ) {
  LinearFunction::v_coeff_pair cp;
  for( Index j = 0 ; j < 3 ; ++j )
   cp.push_back( { & ( *x )[ j ] , A[ i ][ j ] } );
  return( LagBFunction::dual_pair( & ( *y )[ i ] ,
				   new LinearFunction( std::move( cp ) ,
						       b[ i ] ) ) );
  }

 ~LagDual() {
  inner->unregister_Solvers( true );
  // the LagBFunction, and the inner Block with it, are deleted by the
  // Objective, while the multipliers are still there
  robj->set_function( nullptr , eNoMod , true );
  delete root;
  delete robj;
  delete iobj;  // after inner, which does not delete it
  delete y;
  delete box;
  delete x;
  }
 };

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 bool ok = true;

 try {
  // P1: max{ | x_1 - 1 | , | x_2 - 2 | } on R^2 - - - - - - - - - - - - - -
  {
   std::vector< ColVariable > x( 2 );
   auto block = new AbstractBlock();
   block->add_static_variable( x , "x" );
   auto pf = new PolyhedralFunction( { & x[ 0 ] , & x[ 1 ] } ,
				     MultiVector( { { 1 , 0 } , { -1 , 0 } ,
						    { 0 , 1 } , { 0 , -1 } } ) ,
				     RealVector( { -1 , 1 , -2 , 2 } ) , 0 ,
				     true );
   auto obj = new FRealObjective( block , pf );
   obj->set_sense( Objective::eMin , eNoMod );
   block->set_objective( obj , eNoMod );

   auto bsc = configure( block );
   ok = solve_all( block , "P1" , 0 , false , false , TolStop ,
		   [ & x ]( void ) {
		    return( std::max( std::abs( x[ 0 ].get_value() - 1 ) ,
				      std::abs( x[ 1 ].get_value() - 2 ) ) );
		    } ) && ok;
   unconfigure( block , bsc );
   delete block;  // which does not delete the Objective
   delete obj;
   }

  // P2: max{ x_1 , x_2 , - x_1 - x_2 - 3 } on x >= 0- - - - - - - - - - - -
  {
   std::vector< ColVariable > x( 2 );
   for( auto & xi : x ) {
    xi.is_positive( true , eNoMod );
    xi.set_value( 5 );
    }
   auto block = new AbstractBlock();
   block->add_static_variable( x , "x" );
   auto pf = new PolyhedralFunction( { & x[ 0 ] , & x[ 1 ] } ,
				     MultiVector( { { 1 , 0 } , { 0 , 1 } ,
						    { -1 , -1 } } ) ,
				     RealVector( { 0 , 0 , -3 } ) , -1 ,
				     true );
   auto obj = new FRealObjective( block , pf );
   obj->set_sense( Objective::eMin , eNoMod );
   block->set_objective( obj , eNoMod );

   auto bsc = configure( block );
   ok = solve_all( block , "P2" , 0 , false , false ) && ok;
   unconfigure( block , bsc );
   delete block;
   delete obj;
   }

  // P3: a Lagrangian-like concave maximization with sub-Block- - - - - - - -
  {
   std::vector< ColVariable > x( 2 );
   auto root = new AbstractBlock();
   root->add_static_variable( x , "x" );

   auto lf = new LinearFunction( LinearFunction::v_coeff_pair(
				   { { & x[ 0 ] , 0.5 } , { & x[ 1 ] , -0.5 } }
				   ) );
   auto robj = new FRealObjective( root , lf );
   robj->set_sense( Objective::eMax , eNoMod );
   root->set_objective( robj , eNoMod );

   const MultiVector A[ 2 ] = { { { 1 } , { -1 } } , { { 2 } , { -1 } } };
   const RealVector b[ 2 ] = { { 0 , 2 } , { 0 , 3 } };
   std::vector< FRealObjective * > sbobj;
   for( int k = 0 ; k < 2 ; ++k ) {
    auto sb = new AbstractBlock( root );
    auto pf = new PolyhedralFunction( { & x[ k ] } , MultiVector( A[ k ] ) ,
				      RealVector( b[ k ] ) ,
				      Inf< double >() , false );
    auto obj = new FRealObjective( sb , pf );
    obj->set_sense( Objective::eMax , eNoMod );
    sb->set_objective( obj , eNoMod );
    root->add_nested_Block( sb );
    sbobj.push_back( obj );
    }

   // a valid upper bound, which Polyak and FumeroTV need
   root->set_valid_upper_bound( 3.5 );

   auto bsc = configure( root );
   ok = solve_all( root , "P3" , 3 , true , true ) && ok;

   // change the coefficient of x_1: the optimum becomes 2
   lf->modify_coefficient( 0 , -0.5 );
   ok = solve_all( root , "P3'" , 2 , true , true ) && ok;

   // fix x_2 to 0.5: the optimum becomes 1.25
   x[ 1 ].set_value( 0.5 );
   x[ 1 ].is_fixed( true );
   ok = solve_all( root , "P3''" , 1.25 , true , true ) && ok;

   unconfigure( root , bsc );
   delete root;
   delete robj;
   for( auto obj : sbobj )
    delete obj;
   }

  // P4: max{ | x_1 - 1 | , x_2 - 2 , 2 - x_2 }, x_2 added later- - - - - - -
  {
   std::vector< ColVariable > x( 2 );
   auto block = new AbstractBlock();
   block->add_static_variable( x , "x" );
   auto pf = new PolyhedralFunction( { & x[ 0 ] } ,
				     MultiVector( { { 1 } , { -1 } , { 0 } ,
						    { 0 } } ) ,
				     RealVector( { -1 , 1 , -2 , 2 } ) , 0 ,
				     true );
   auto obj = new FRealObjective( block , pf );
   obj->set_sense( Objective::eMin , eNoMod );
   block->set_objective( obj , eNoMod );

   auto bsc = configure( block );
   ok = solve_all( block , "P4" , 2 , false , false ) && ok;

   // add x_2: the optimum becomes 0
   pf->add_variable( & x[ 1 ] , RealVector( { 0 , 0 , 1 , -1 } ) );
   ok = solve_all( block , "P4'" , 0 , false , false ) && ok;

   unconfigure( block , bsc );
   delete block;
   delete obj;
   }

  // P5: P3, then x_3 >= 0 added to the linear function and to a component
  {
   std::vector< ColVariable > x( 3 );
   x[ 2 ].is_positive( true , eNoMod );
   auto root = new AbstractBlock();
   root->add_static_variable( x , "x" );

   auto lf = new LinearFunction( LinearFunction::v_coeff_pair(
				   { { & x[ 0 ] , 0.5 } , { & x[ 1 ] , -0.5 } }
				   ) );
   auto robj = new FRealObjective( root , lf );
   robj->set_sense( Objective::eMax , eNoMod );
   root->set_objective( robj , eNoMod );

   const MultiVector A[ 2 ] = { { { 1 } , { -1 } } , { { 2 } , { -1 } } };
   const RealVector b[ 2 ] = { { 0 , 2 } , { 0 , 3 } };
   std::vector< FRealObjective * > sbobj;
   std::vector< PolyhedralFunction * > sbpf;
   for( int k = 0 ; k < 2 ; ++k ) {
    auto sb = new AbstractBlock( root );
    auto pf = new PolyhedralFunction( { & x[ k ] } , MultiVector( A[ k ] ) ,
				      RealVector( b[ k ] ) ,
				      Inf< double >() , false );
    auto obj = new FRealObjective( sb , pf );
    obj->set_sense( Objective::eMax , eNoMod );
    sb->set_objective( obj , eNoMod );
    root->add_nested_Block( sb );
    sbobj.push_back( obj );
    sbpf.push_back( pf );
    }

   root->set_valid_upper_bound( 3.5 );

   auto bsc = configure( root );
   ok = solve_all( root , "P5" , 3 , true , true ) && ok;

   // add x_3: the optimum stays 3, at x_3 = 0
   lf->add_variable( & x[ 2 ] , 0 );
   sbpf[ 0 ]->add_variable( & x[ 2 ] , RealVector( { 0.5 , -1 } ) );
   ok = solve_all( root , "P5'" , 3 , true , true ) && ok;

   unconfigure( root , bsc );
   delete root;
   delete robj;
   for( auto obj : sbobj )
    delete obj;
   }

  // P6: a Lagrangian dual whose relaxed constraints grow - - - - - - - - - -
  {
   LagDual ld( 1 );
   auto bsc = configure( ld.root );
   ok = solve_all( ld.root , "P6" , -5 , true , true ) && ok;

   // relax x_2 + x_3 <= 1 too: the optimum becomes -4
   ld.lbf->add_dual_pairs( LagBFunction::v_dual_pair( { ld.pair( 1 ) } ) );
   ok = solve_all( ld.root , "P6'" , -4 , true , true ) && ok;
   unconfigure( ld.root , bsc );
   }

  // P6ref: the same with both constraints relaxed from the start- - - - - -
  {
   LagDual ld( 2 );
   auto bsc = configure( ld.root );
   ok = solve_all( ld.root , "P6ref" , -4 , true , true ) && ok;
   unconfigure( ld.root , bsc );
   }

  // P7: max{ - 1e4 x , 1e4 x - 2e8 } from x = 0, no lower bound - - - - - -
  {
   std::vector< ColVariable > x( 1 );
   auto block = new AbstractBlock();
   block->add_static_variable( x , "x" );
   auto pf = new PolyhedralFunction( { & x[ 0 ] } ,
				     MultiVector( { { -1e4 } , { 1e4 } } ) ,
				     RealVector( { 0 , -2e8 } ) ,
				     - Inf< double >() , true );
   auto obj = new FRealObjective( block , pf );
   obj->set_sense( Objective::eMin , eNoMod );
   block->set_objective( obj , eNoMod );

   auto bsc = configure( block , "SGBSCfg-far.txt" );
   ok = solve_all( block , "P7" , -1e8 , false , false , 5e-2 ) && ok;
   unconfigure( block , bsc );
   delete block;
   delete obj;
   }
  }
 catch( std::exception & e ) {
  std::cerr << "SubGradSolver_unit_test: " << e.what() << std::endl;
  return( 1 );
  }

 std::cout << "SubGradSolver: " << ( ok ? "all tests passed" :
				     "some tests FAILED" ) << std::endl;

 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
