import numpy
import pytest

from mangadap.datacube import DataCube
from mangadap.spectra import RowStackedSpectra
from mangadap.util.bitmask import BitMask


@pytest.mark.parametrize('cls,shape', [(DataCube, (2, 3, 5)), (RowStackedSpectra, (6, 5))])
def test_optional_mask(cls, shape):
    wave = numpy.arange(5.) + 5000.
    flux = numpy.arange(30.).reshape(shape)
    kwargs = {}
    if cls is DataCube:
        kwargs['meta'] = dict(z=0., vdisp=100., ell=0.3, pa=25., reff=2., ebv=0., drpcrit=False)
    spectra = cls(wave=wave, flux=flux, **kwargs)
    assert spectra.fluxhdr is not spectra.prihdr
    assert spectra.mask.shape == shape
    assert spectra.mask.dtype == bool
    data = spectra.copy_to_masked_array()
    assert not numpy.any(data.mask)
    assert numpy.array_equal(data.data, flux.reshape(6, 5))

    with pytest.warns(UserWarning, match='Bitmask provided but no mask'):
        spectra = cls(wave=wave, flux=flux, bitmask=BitMask(['BAD']), **kwargs)
    assert not numpy.any(spectra.copy_to_masked_array(flag='BAD').mask)
    spectra.mask.flat[0] = spectra.bitmask.turn_on(0, 'BAD')
    assert numpy.sum(spectra.copy_to_masked_array(flag='BAD').mask) == 1


def test_rectify_without_rejection_flags():
    flux = numpy.ones((3, 8))
    xpos = numpy.array([-1., 0., 1.])[:,None] * flux
    with pytest.warns(UserWarning, match='Bitmask provided but no mask'):
        rss = RowStackedSpectra(numpy.arange(8.) + 5000., flux, ivar=flux, xpos=xpos,
                                ypos=numpy.zeros_like(flux), bitmask=BitMask(['BAD']))
    rss.mask[0,2] = rss.bitmask.turn_on(0, 'BAD')
    # With no rejection flags, all three fibers should contribute.
    matrix = rss.rectification_transfer_matrix(2, 0.5, 1.6, 0.7, quiet=True)
    assert numpy.all(matrix.sum(axis=0) > 0)
    flagged = rss.rectification_transfer_matrix(2, 0.5, 1.6, 0.7, quiet=True, rej_flag='BAD')
    assert flagged[:,0].nnz == 0
    restored = rss.rectification_transfer_matrix(2, 0.5, 1.6, 0.7, quiet=True)
    numpy.testing.assert_allclose(restored.toarray(), matrix.toarray())
