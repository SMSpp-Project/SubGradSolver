/*--------------------------------------------------------------------------*/
/*--------------------------- File Polyak.h --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Definition of the class Polyak, which implements the Stepsize interface
 * [see Stepsize.h] with the simplest target value stepsize rule, whose
 * factor \f$ \beta \f$ is constant (or halved when the value does not
 * improve) and whose level is the best known lower bound on the function.
 * For details see
 *
 *  B.T. Polyak. "Minimization of unsmooth functionals"
 *  Zh. Vychisl. Mat. Fiz. 9(3), 509-521, 1969
 *
 *  M. Held, P. Wolfe, H.P. Crowder. "Validation of subgradient
 *  optimization" Mathematical Programming 6, 62-88, 1974
 *
 *  M.L. Fisher. "The Lagrangian relaxation method for solving integer
 *  programming problems" Management Science 27(1), 1-18, 1981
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
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __Polyak
 #define __Polyak  /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Stepsize.h"

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASSES ------------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup Polyak_CLASSES Classes in Polyak.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS Polyak --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Polyak target value stepsize rule
/** The class Polyak implements a target value stepsize rule whose level
 * \f$ f^{lev}_i \f$ is the target of the Stepsize [see
 * Stepsize::read_target()], which therefore must be finite: the best known
 * lower bound on the function, i.e., the (possibly conditional) valid bound
 * of the Block or the sum of those of the components [see SubGradSolver],
 * or the cutoff on the value of a point if larger. With the parameter
 * intPolyakHalve of SubGradSolver at N > 0 (by default, N = 100),
 * \f$ \beta_i \f$ starts from dblPolyakBeta (by default, 1.99) and is halved
 * whenever the best value has not decreased (by a relative 1e-6) for N
 * consecutive iterations, the count restarting after each halving and each
 * improvement, as in the rule of Held, Wolfe and Crowder (in the form given
 * by Fisher, who starts from \f$ \beta = 2 \f$): this is meant for a level
 * below the optimal value (in a branch-and-bound, the incumbent), with
 * which a constant \f$ \beta \f$ makes the iterates wander in a band
 * around the optimal set whose width grows with \f$ \beta \f$; the
 * default starts just below 2, since with a level equal to the optimal
 * value a \f$ \beta \f$ at 2 makes each step a reflection, which brings
 * the iterate closer to the optimal set by a factor of only
 * \f$ \beta ( 2 - \beta ) \f$ while the value keeps improving, so that
 * no halving happens. With
 * intPolyakHalve at 0, \f$ \beta_i = \beta \f$ is constant; the rule is
 * then the one with the strongest convergence properties when the level is
 * the optimal value, and it can be quite slow when it is not tight. Along
 * the subgradient (i.e., without a Deflection) the rule converges for any
 * \f$ \beta \in ( 0 , 2 ) \f$ (Polyak, 1969), hence the safe rule of
 * SubGradSolver bounds \f$ \beta_i \f$ by 2 rather than 1 [see
 * get_max_beta_undeflected()].
 *
 * The halvings make the steps summable, and therefore they can stop the
 * iterates away from the optimal set; the parameter dblPolyakBetaMin of
 * SubGradSolver gives \f$ \beta_i \f$ a floor \f$ \beta^{min}_i \f$,
 * i.e., \f$ \beta_i \geq \beta^{min}_i \f$ at each iteration while
 * intPolyakHalve is positive. A positive value is the floor itself; a
 * negative value \f$ - c \f$ ties it to the accuracy required. In fact,
 * with a level \f$ \delta \f$ below the optimal value \f$ f^* \f$ and
 * a constant \f$ \beta \in ( 0 , 2 ) \f$, the best value gets
 * (asymptotically) within \f$ f^* + \beta \delta / ( 2 - \beta ) \f$,
 * and \f$ \delta \leq f^{best}_i - f^{lev}_i \f$; hence, with
 * \f$ \varepsilon_i \f$ the error allowed on \f$ f^{best}_i \f$ by
 * dblRelAcc and dblAbsAcc, the floor is
 * \f[
 *   \beta^{min}_i = \min\{ \, c \, \frac{ 2 \varepsilon_i }
 *                    { f^{best}_i - f^{lev}_i + \varepsilon_i } \, , \,
 *                    \beta_0 \, \}
 * \f]
 * (with \f$ \beta_0 \f$ = dblPolyakBeta), below which a halving no
 * longer improves the accuracy that the band guarantees, while it slows the
 * method. The floor rises as the best value approaches the level, and
 * \f$ \beta_i \f$ with it. With 0 (the default) there is no floor. */

class Polyak : public Stepsize
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: takes the SubGradSolver using the rule
 explicit Polyak( SubGradSolver * slvr = nullptr )
  : Stepsize( slvr ) , NoImpr( 0 ) , FiRef( Inf< FunctionValue >() ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~Polyak() override = default;  ///< destructor: it is empty

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

 void format( void ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR STEPSIZE COMPUTATION --------------------*/
/*--------------------------------------------------------------------------*/

 /// sets \f$ \beta \f$ (possibly halved) and the level; throws if no
 /// target is known
 void new_step( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// along the subgradient, the rule converges for any beta in ( 0 , 2 )

 [[nodiscard]] FunctionValue get_max_beta_undeflected( void ) const override {
  return( 2 );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 bool update_target_level( void ) override;

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the floor of beta given by dblPolyakBetaMin, Beta0 being dblPolyakBeta
 [[nodiscard]] FunctionValue floor_beta( FunctionValue Beta0 ) const;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE DATA STRUCTURES  -------------------------*/
/*--------------------------------------------------------------------------*/

 Index NoImpr;         ///< iterations without improvement since the count
                       ///< last restarted
 FunctionValue FiRef;  ///< the best value when the count last restarted

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class Polyak )

/** @} end( group( Polyak_CLASSES ) ) */
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* Polyak.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File Polyak.h ------------------------------*/
/*--------------------------------------------------------------------------*/
