/*
 * modelnonrevfixedeq.h
 *
 *  Created on: 20/10/2026
 *      Author: Peter Goodman
 *
 * NQC: the non-reversible amino-acid model whose stationary distribution is fixed to a target
 * pi* given by the user. Its 360 free parameters are the jump-chain log-ratio coordinates of the
 * chart in namespace fixedeq below, and every Q it decomposes is built from them, so pi* Q = 0 at
 * every likelihood evaluation and pi* is the root distribution. pi* is never re-solved from Q or
 * changed after construction.
 */

#ifndef MODELNONREVFIXEDEQ_H_
#define MODELNONREVFIXEDEQ_H_

#include <cstdint>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "modelprotein.h"

/*
 * The jump-chain log-ratio chart of the fixed-equilibrium non-reversible model. For a strictly
 * positive target pi*, it maps n(n-2) unconstrained coordinates one-to-one onto the generators Q
 * with positive off-diagonal rates, zero row sums, pi* Q = 0 and unit mean rate at pi*:
 *
 *   z -> K   row softmax over the destinations j != i, with the reference logit z_{i,r(i)} = 0
 *   K -> nu  nu K = nu, sum(nu) = 1
 *   q_ij = (nu_i / pi*_i) K_ij,  q_ii = -sum_{j != i} q_ij
 *
 * Coordinates are row-major; within row i they run over the destinations other than i and r(i)
 * in increasing index. Pure functions of their arguments, with no static mutable state and no
 * process exit, so that they can be called inside PartitionModel's OpenMP loop. A function that
 * can fail returns a Status and writes its outputs only when it returns Status::ok.
 */

namespace fixedeq {

enum class Status {
    ok,
    invalidInput,          // wrong sizes, or a reference that is out of range or on the diagonal
    nonFiniteCoordinate,
    softmaxUnderflow,      // a jump probability rounds to exactly zero
    nonPositiveNu,         // the jump chain's stationary vector is not finite and positive
    nonFiniteRate,
    nonPositiveRate,       // an off-diagonal rate is not strictly positive
    invalidTarget
};

const char *statusText(Status status);

/** forward-difference step: eta max(scale, |x|) */
const double STEP_ETA = 1e-4;
const double STEP_SCALE = 1.0;

/** the jump matrix K of coordinates z (size n(n-2)), with zero diagonal */
Status jumpMatrix(const Eigen::VectorXd &z, const std::vector<int> &ref, Eigen::MatrixXd &K);

/** x with x M = 0 and sum(x) = 1, from [1^T; M^T] x = e_1 by column-pivoted Householder QR, as
    computeStateFreqFromQMatrix solves pi from Q (model/modelmarkov.cpp) */
Status solveStationary(const Eigen::MatrixXd &M, Eigen::VectorXd &x);

/** Q and nu of a jump matrix K at target pi */
Status generatorFromJump(const Eigen::MatrixXd &K, const Eigen::VectorXd &pi, Eigen::MatrixXd &Q,
                         Eigen::VectorXd &nu);

/** jumpMatrix followed by generatorFromJump */
Status build(const Eigen::VectorXd &z, const Eigen::VectorXd &pi, const std::vector<int> &ref,
             Eigen::MatrixXd &Q, Eigen::VectorXd &nu);

/** the coordinates of Q: K_ij = q_ij / (-q_ii), z_ij = log(K_ij / K_{i,r(i)}); no box is applied */
Status inverse(const Eigen::MatrixXd &Q, const std::vector<int> &ref, Eigen::VectorXd &z);

/** the row maxima of Q's off-diagonal entries, ties to the lower index */
std::vector<int> references(const Eigen::MatrixXd &Q);

/** q_ij = R_ij pi_j for symmetric exchangeabilities R, normalized to unit mean rate */
Status reversibleSeed(const Eigen::MatrixXd &R, const Eigen::VectorXd &pi, Eigen::MatrixXd &Q);

/** Q0's jump chain rebuilt at pi: the flux-preserving transfer of a non-reversible seed */
Status transferSeed(const Eigen::MatrixXd &Q0, const Eigen::VectorXd &pi, Eigen::MatrixXd &Q);

/** residuals of a generator against target pi and the nu it was built with; reported, never used
    to reject */
struct Diagnostics {
    double stationarity;        // max_j |(pi Q)_j|
    double row_sums;            // max_i |sum_j q_ij| / (-q_ii)
    double mean_rate_error;     // |sum_i pi_i (-q_ii) - 1|
    double min_rate;            // min off-diagonal q_ij
    double min_flux;            // min off-diagonal pi_i q_ij
    double nu_residual;         // max_j |(nu K)_j - nu_j|, K = q_ij / (-q_ii)
    double exit_rate_mismatch;  // max_i |-q_ii - nu_i / pi_i| / (nu_i / pi_i)
};

Diagnostics diagnostics(const Eigen::MatrixXd &Q, const Eigen::VectorXd &pi, const Eigen::VectorXd &nu);

/**
    Read a target written as `count` decimal numbers separated by commas, ASCII whitespace or
    slashes. Every entry must be greater than 0 and at least min_freq, and the sum,
    taken left to right, within 1e-6 of 1; the entries are then divided by that sum once. On
    success writes pi and the raw sum; otherwise writes only error.
*/
Status parseTarget(const std::string &text, int count, double min_freq, Eigen::VectorXd &pi,
                   double &raw_sum, std::string &error);

/**
    Signed forward-difference step for coordinate x: h0 = eta max(scale, |x|), negated when
    x + h0 > upper, returned as the displacement (x + h0) - x that the probe actually makes, as
    Optimization::derivativeFunk does. When |x| >= h0 the subtraction is exact, though the
    displacement can still differ from h0, which rounds when x + h0 is formed.
*/
double scaledStep(double x, double upper, double eta = STEP_ETA, double scale = STEP_SCALE);

/** the central step of the export's first-order test: FIRST_ORDER_ETA max(1, |x|) */
const double FIRST_ORDER_ETA = 1e-3;

struct FirstOrder {
    double statistic;   // max_k s_k
    int coordinate;     // its 0-based index, the lowest on a tie
    int at_lower, at_upper, outside;
    bool passed;        // statistic < gtol and no coordinate outside [lower, upper]
};

/**
    The export's label from coordinates x and the gradient g of -lnL at them. The usable part
    of g_k is |g_k| inside the box, max(0, -g_k) at the lower bound and max(0, g_k) at the upper, where
    only a move into the box is possible; s_k = usable_k max(|x_k|, 1) / max(|f|, 1), the scaling of
    dfpmin's gradient test. Unequal or empty sizes, a non-finite value, lower > upper or gtol <= 0 is
    invalidInput.
*/
Status firstOrderTest(const Eigen::VectorXd &x, const Eigen::VectorXd &g, double lower, double upper,
                      double f, double gtol, FirstOrder &out);

}  // namespace fixedeq

class IQTree;
class PartitionModel;

class ModelNonrevFixedEq : public ModelProtein
{
public:
    /** the model name */
    static const char *const NAME;

    /** @return true if model_name is NQC's name, in any case */
    static bool isName(const string &model_name);

    /** stop with an error if model is an NQC model; called where mixture components are created */
    static void refuseAsMixtureComponent(ModelSubst *model);

    /** for tree's NQC model, or each linked NQC model of a partitioned tree: write the export
        files, run the first-order diagnostic and print the end-of-run summary */
    static void reportRun(IQTree &tree, ostream &out);

    /**
        constructor
        @param model_params text in braces after the name; must be empty
        @param freq frequency type from the model string; must be user-defined
        @param freq_params the target pi*, as written in +F{...} or defined for +F<name>
        @param tree associated phylogenetic tree
        @param models_block the built-in and user-defined models
    */
    ModelNonrevFixedEq(string model_params, StateFreqType freq, string freq_params, PhyloTree *tree,
                       ModelsBlock *models_block);

    /** -lnL at x, or 1e30 when the coordinates do not build a valid Q */
    virtual double targetFunk(double x[]);

    /** forward differences with a step scaled to each coordinate, for single-model fits */
    virtual double derivativeFunk(double x[], double dfx[]);

    virtual void setBounds(double *lower_bound, double *upper_bound, bool *bound_check);

    /** ModelMarkov::optimizeParameters, then the returned point re-scored and reported */
    virtual double optimizeParameters(double gradient_epsilon);

    /** build Q from the coordinates, then decompose it as the base class does */
    virtual void decomposeRateMatrixNonrev();

    /** pi*, without the base class's renormalization */
    virtual void getStateFrequency(double *state_freq, int mixture = 0);

    /** these accept only pi* itself */
    virtual void setStateFrequency(double *state_freq);
    virtual void adaptStateFrequency(double *state_freq);

    /** these stop with an error, since every caller is refused */
    virtual void setRateMatrix(double *rate_mat);
    virtual void setFullRateMatrix(double *rate_mat, double *freq);

    virtual void startCheckpoint();
    virtual void saveCheckpoint();
    virtual void restoreCheckpoint();

    /** called by PartitionModel before each linked fit: collects the partition models linked under
        this model's name and stops with an error unless they all share its target, references,
        domain and coordinates */
    void startLinkedFit(PartitionModel &partition_model);

    /** the scaled forward differences on the linked objective, for PartitionModel::derivativeFunk */
    double linkedDerivative(Optimization &objective, double x[], double dfx[]);

    /** called by PartitionModel after each linked fit: the post-fit checks, recorded in every linked
        model */
    void endLinkedFit(double optimizer_score);

protected:
    virtual void setVariables(double *variables);
    virtual bool getVariables(double *variables);

private:
    /** false until the constructor finishes; until then the overrides defer to the base class,
        because IQ-TREE's model readers decompose and print while NQC reads its seed */
    bool constructed;

    /** the partition models of the current linked fit, in the order PartitionModel::targetFunk sums
        them */
    std::vector<ModelSubst*> linked;

    string start_text;
    string target_text;
    Eigen::VectorXd target;
    double target_raw_sum;
    std::vector<int> ref;
    double lower, upper;

    /** coordinates last received from the optimizer, and the last ones that built a valid Q,
        which are the published state */
    Eigen::VectorXd trial, accepted;
    bool build_failed;
    Eigen::MatrixXd Q;
    Eigen::VectorXd nu;

    /** the post-fit record: counters, the scores of the fit that produced the accepted state (NaN
        when unknown), and the bound activity and residuals of the accepted state */
    int fits, accepted_fit;
    int64_t evaluations;
    bool fit_starting;
    bool gradient_printed;
    double start_lnl, optimizer_lnl, rescored_lnl;
    int at_lower, at_upper, outside;
    fixedeq::Diagnostics residuals;

    void refuseUnsupported(const string &model_params, StateFreqType freq, const string &freq_params);
    void readSeed(ModelsBlock *models_block, Eigen::MatrixXd &seed);
    double scaledDerivative(Optimization &objective, double x[], double dfx[]);
    void checkFit(double optimizer_score);
    double rescore();
    void recordFit(double start, double optimizer_score, double rescored);
    void reportFit();
    void measureState();
    void writeState(ostream &out);
    void printMatrix(ostream &out, const double *m);

    /** the central differences of -lnL at export and the label they give */
    struct ExportDiagnostic {
        double f0;              // -lnL at the accepted coordinates
        Eigen::VectorXd g;      // central differences of -lnL
        int failed;             // probes that gave no valid matrix
        int evaluations;
        fixedeq::FirstOrder test;
        string label, reason;
    };

    void exportRun(PhyloTree &tree, Optimization &objective, const std::vector<ModelNonrevFixedEq*> &objects,
                   int linked_partitions, ostream &out);
    void writeQmat(const string &file);
    ExportDiagnostic exportDiagnostic(PhyloTree &tree, Optimization &objective,
                                      const std::vector<ModelNonrevFixedEq*> &objects);
    void writeSummary(ostream &out, int linked_partitions, const ExportDiagnostic &d, const string &qmat_file,
                      const string &info_file);
    void writeExportInfo(const string &file, int linked_partitions, const ExportDiagnostic &d,
                         const string &qmat_file);
};

#endif /* MODELNONREVFIXEDEQ_H_ */
