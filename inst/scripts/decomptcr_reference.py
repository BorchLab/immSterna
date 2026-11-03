"""Faithful transcription of the DecompTCR Pyro model.

Transcribed by hand from
  GVHD_Reproducibility/DecompTCR/decompTCR/tools/_basis_decomposition/model_batch.py
(azizilab/GVHD_Reproducibility), classes RealFunction and BasisDecomposition,
normalized_mode=True branch only, plus get_basis().

Transcribed rather than imported so that nothing from the cloned repository
is executed. Every deviation would make the fixture unfaithful, so the
differences that matter are called out inline and a separate review checks
this file against the original.

Quirks reproduced on purpose:
  * the bias prior scale is 1 / sqrt(fan_in), NOT inverse_length_scale /
    sqrt(fan_in) as the weight prior is. Almost certainly an oversight
    upstream, but the published basis shapes depend on it.
  * each basis component is divided by its own running maximum over the
    evaluated times, plus 1e-6.
  * beta is drawn on the simplex and then multiplied by a free per-clone
    scale, so the effective weights are not on the simplex at all.
  * the per-clone noise scale is multiplied by the same per-clone scale.
"""

import torch
import pyro
import pyro.distributions as dist


class RealFunction(pyro.nn.PyroModule):
    def __init__(self, *hidden_dims, inverse_length_scale, sigmoid_output=False):
        super(RealFunction, self).__init__()
        dimensions = [1, *hidden_dims, 1]
        self.sigmoid_output = sigmoid_output
        layers = []
        for in_features, out_features in zip(dimensions, dimensions[1:]):
            layer = pyro.nn.PyroModule[torch.nn.Linear](in_features, out_features)
            layer.weight = pyro.nn.PyroSample(
                dist.Normal(0.0, inverse_length_scale / in_features ** 0.5)
                .expand(torch.Size([out_features, in_features]))
                .to_event(2)
            )
            # Not scaled by inverse_length_scale. Deliberate: see module docstring.
            layer.bias = pyro.nn.PyroSample(
                dist.Normal(0.0, 1.0 / in_features ** 0.5)
                .expand(torch.Size([out_features]))
                .to_event(1)
            )
            layers.append(layer)

        self.layers = layers
        for i in range(len(layers)):
            setattr(self, f"layer_{i}", layers[i])

        self.activation = torch.nn.Tanh()

    def forward(self, x):
        if len(x.size()) == 1:
            x = x.view((-1, 1))
        for i in range(len(self.layers) - 1):
            layer = getattr(self, f"layer_{i}")
            x = layer(x)
            x = self.activation(x)
        layer = getattr(self, f"layer_{len(self.layers) - 1}")
        x = layer(x)
        if self.sigmoid_output:
            x = torch.sigmoid(x)
        return x


class BasisDecomposition(torch.nn.Module):
    def __init__(self, K, n_clones, batch_size, beta_prior=1.0,
                 inverse_length_scale=1.0, normalized_mode=True):
        super().__init__()
        self.K = K
        self.normalized_mode = normalized_mode
        self.trajectory_basis = pyro.nn.PyroModule[torch.nn.ModuleList](
            [RealFunction(32, 32, inverse_length_scale=inverse_length_scale,
                          sigmoid_output=self.normalized_mode)
             for _ in range(self.K)]
        )
        self.beta_prior = beta_prior
        self.n_clones = n_clones
        self.batch_size = batch_size

    @property
    def gene_scales(self):
        return torch.exp(pyro.param("gene_scale", torch.zeros(self.n_clones, 1)))

    @property
    def std(self):
        return torch.exp(pyro.param("std", torch.zeros(self.n_clones, 1)))

    def forward(self, times, data):
        basis = self.get_basis(times)

        betas = pyro.sample(
            "beta",
            dist.Dirichlet(torch.ones(self.K) * self.beta_prior)
            .expand(torch.Size([self.n_clones])).to_event(1),
        )
        gene_scales = self.gene_scales
        betas = betas * gene_scales
        std = self.std * gene_scales

        gene_patterns = torch.einsum("gk, tk -> gt", betas, basis)

        with pyro.plate("t", len(times), dim=-1):
            with pyro.plate("g", size=data.shape[0],
                            subsample_size=self.batch_size, dim=-2) as ind:
                pyro.sample(
                    "obs",
                    dist.NanMaskedNormal(gene_patterns.index_select(0, ind),
                                         std.index_select(0, ind)),
                    obs=data.index_select(0, ind),
                )
        return basis

    def get_basis(self, times):
        basis = [trajectory(times) for trajectory in self.trajectory_basis]
        basis = [b / (b.max() + 1e-6) for b in basis]
        basis = torch.cat(basis, dim=1)
        return basis
