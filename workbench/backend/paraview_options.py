"""Arguments shared by the ParaView MCP tools and Workbench service."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator


Preset = Literal['result', 'shear']
Pane = Literal['left', 'right']
Frame = Annotated[int, Field(ge=-1)]
ExportName = Annotated[str, Field(pattern=r'^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$')]


class ViewOptions(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)

    field: Annotated[str, Field(min_length=1, max_length=96)] | None = None
    association: Literal['POINTS', 'CELLS'] | None = None
    component: Literal['Magnitude', 'X', 'Y', 'Z', 'XX', 'YY', 'ZZ', 'XY', 'YZ', 'XZ'] | None = None
    palette: Annotated[str, Field(min_length=1, max_length=96)] | None = None
    color_range: tuple[float, float] | Literal['auto'] | None = None
    representation: Literal['surface', 'edges', 'wireframe', 'points'] | None = None
    camera: Literal['isometric', 'top', 'front', 'right', 'fit'] | None = None
    deformation: Annotated[float, Field(ge=0)] | None = None

    @model_validator(mode='after')
    def validate_range(self):
        if isinstance(self.color_range, tuple) and self.color_range[0] >= self.color_range[1]:
            raise ValueError('color_range must be increasing')
        return self


class ExportOptions(BaseModel):
    model_config = ConfigDict(extra='forbid')

    format: Literal['png', 'gif'] = 'png'
    name: ExportName | None = None
    fps: Annotated[int, Field(gt=0)] = 12
    first_frame: Annotated[int, Field(ge=0)] = 0
    last_frame: Frame = -1
    stride: Annotated[int, Field(gt=0)] | None = 1
